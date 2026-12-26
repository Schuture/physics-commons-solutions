"""
Coupled steady-state 1D one-zone kinetic lepto-hadronic radiation-transfer solver
for PC-008604 (neutrino & escaping cosmic-ray output of blazar jets).

Solves self-consistently for comoving steady-state distributions:
  - n_e(gamma)     : primary + secondary (gamma-gamma, Bethe-Heitler, pi+-) e+/e-
  - n_p(gamma_p)   : primary cosmic-ray protons (with cooling & escape)
  - n_ph(x)        : internal photons with SSA + internal gamma-gamma absorption
                     and full multi-generation electromagnetic pair cascades
  - Q_nu(E_nu)     : all-flavor & per-flavor (nue, nuebar, numu, numubar) neutrinos
  - Q_CR_esc(E_p)  : escaping cosmic-ray protons (advective / Bohm / Kolmogorov)

All units are CGS internally; dimensionless photon energy x = eps'/(m_e c^2).
Uses Numba JIT for all double-loop radiative matrices (single-core friendly).
"""

from dataclasses import dataclass, field, asdict
import math
import numpy as np
from numba import njit

import microphysics as mp


# ---------------------------------------------------------------------------
# Configuration & blazar parameter structures
# ---------------------------------------------------------------------------
@dataclass
class SolverConfig:
    n_dec_e: int = 16           # electron Lorentz-factor grid points per decade
    n_dec_p: int = 16           # proton Lorentz-factor grid points per decade
    n_dec_ph: int = 16          # photon energy grid points per decade
    log_ge_min: float = 0.0     # gamma_e in [1, 1e9]
    log_ge_max: float = 9.0
    log_gp_min: float = 0.0     # gamma_p in [1, 1e10]
    log_gp_max: float = 10.0
    log_x_min: float = -12.0    # x = eps'/(m_e c^2) in [1e-12, 1e13] (~5e-7 eV to ~5e18 eV)
    log_x_max: float = 13.0
    escape_mode: str = "advective"   # "advective", "bohm", "kolmogorov"
    eta_B: float = 1.0               # gyrofactor for diffusive escape (D = eta_B r_L c / 3)
    esc_geom: str = "leaky"          # "leaky" (1/(1+tau)) or "sphere" (exact uniform sphere)
    bh_shape: str = "broad_ka08"     # "narrow" (peaked at gamma_p) or "broad_ka08"
    include_cascades: bool = True    # gamma-gamma absorption & e+e- pair reinjection
    include_gg_abs: bool = True      # gamma-gamma opacity even if reinjection off
    include_ssa: bool = True         # synchrotron self-absorption
    include_psyn: bool = True        # proton synchrotron cooling & emission
    include_bh: bool = True          # Bethe-Heitler cooling & e+e- pair injection
    include_pg: bool = True          # photopion (Kelner & Aharonian 2008)
    include_ext: bool = True         # BLR + torus external fields (if R_diss > 0)
    include_adiabatic: bool = False  # adiabatic cooling (-gamma / t_ad, t_ad = R'/c)
    t_esc_factor: float = 1.0        # t_esc = t_esc_factor * R'/c (1.0 matches AM3)
    max_iter: int = 80
    tol: float = 1e-7
    damping: float = 0.5             # Picard relaxation factor in (0, 1]
    cache_matrices: bool = True      # cache geometry-independent dimensionless matrices


@dataclass
class BlazarParams:
    name: str = "archetype"
    blazar_class: str = "FSRQ"
    z: float = 0.54
    R_blob: float = 1.0e15           # cm (comoving blob radius)
    B: float = 0.7                   # G (comoving magnetic field)
    Gamma_b: float = 20.0            # bulk Lorentz factor
    delta_D: float = 20.0            # Doppler factor (= Gamma_b for theta_obs = 1/Gamma_b)
    M_BH: float = 5.0e8              # M_sun
    L_disk: float = 2.0e45           # erg/s
    R_diss: float = 2.0e17           # cm (0 disables external fields, matching BL Lac setup)
    xi_torus: float = 0.3            # torus covering factor (Rodrigues+ 2024 Sec. 2.3)
    T_torus: float = 500.0           # K
    xi_BLR_Lya: float = 0.10         # H Ly-alpha (10.2 eV) fraction of L_disk
    xi_BLR_HeII: float = 0.05        # He II Ly-alpha (40.8 eV) fraction of L_disk
    xi_BLR_disk: float = 0.01        # Thomson-scattered disk fraction of L_disk
    # Primary injected electrons (comoving power before losses)
    L_e: float = 2.0e42              # erg/s
    gamma_e_min: float = 200.0
    gamma_e_max: float = 3.0e5
    alpha_e: float = 2.5
    # Primary injected protons (comoving power before losses)
    L_p: float = 0.0                 # erg/s
    gamma_p_min: float = 100.0
    gamma_p_max: float = 1.0e6
    alpha_p: float = 1.0             # matches Rodrigues+ 2024 fixed alpha_p = 1.0
    # Optional exponential cutoff sharpness (1 = exp(-g/gmax))
    cutoff_exp: bool = True


# ---------------------------------------------------------------------------
# Fast Numba matrix builders and kinetic kernels
# ---------------------------------------------------------------------------
@njit(cache=True)
def _build_synch_matrix(g_grid, x_grid, dlnx, B, mass_ratio):
    """
    Build S[k, i] = dN_ph / (dt dx) [cm^0 s^-1 per unit x] emitted by ONE particle
    of Lorentz factor g_grid[i] and mass m = (1/mass_ratio) * m_e.
    Wait: returns dimensionless-energy emissivity matrix multiplied by dlnx*x_k?
    No, S[k, i] is (dN_ph / (dt dx)) evaluated at x_grid[k], so:
      Q_ph[k] = sum_i S[k, i] * N_part[i]   (where N_part[i] = n[i] * dg[i])
    Check power:
      int x * Q_ph(x) dx * m_e c^2 = sum_k x_k^2 dlnx Q_ph[k] m_e c^2
                                   = (4/3) sigma_T c u_B gamma^2 * mass_ratio^2 (for e:1, p:(me/mp)^2)
    Wait: proton P_syn = (me/mp)^2 * (4/3) sigma_T c u_B gamma_p^2, and nu_c scales by mass_ratio.
    """
    nx = x_grid.shape[0]
    ng = g_grid.shape[0]
    S = np.zeros((nx, ng))
    # nu_c for electron: 3 e B gamma^2 / (4 pi m_e c)
    # x_c = h nu_c / (m_e c^2) = (B / B_crit) * 1.5 * gamma^2 * mass_ratio
    xc_pref = 1.5 * (B / mp.B_CRIT) * mass_ratio
    # P_nu = sqrt(3) e^3 B / (m_e c^2) * mass_ratio * G(nu/nu_c)
    # Wait: for particle of mass m = m_e / mass_ratio, P_nu = sqrt(3) e^3 B / (m c^2) * G(x/xc)
    # dN/(dt dx) = P_nu * (dnu/dx) / (eps) = P_nu / (h * x)
    pref = math.sqrt(3.0) * (mp.E_CHARGE ** 3) * B * mass_ratio / (mp.ME_C2_ERG * mp.H_PLANCK)
    for i in range(ng):
        g = g_grid[i]
        xc = xc_pref * g * g
        if xc <= 0.0:
            continue
        for k in range(nx):
            xk = x_grid[k]
            ratio = xk / xc
            if ratio < 1e-14 or ratio > 600.0:
                continue
            Gval = mp.synch_G_akp10(ratio)
            if Gval > 0.0:
                S[k, i] = (pref / xk) * Gval
    return S


@njit(cache=True)
def _build_ic_3d_sparse_or_apply(n_ph_tot, g_grid, x_grid, dlnx, ne_bin):
    """
    Apply full Klein-Nishina Jones (1968) IC kernel directly (O(N_g * N_x^2) with
    tight kinematic skipping -> very fast in Numba: ~5 ms for N=200!).
    Returns:
      Q_ic[k]    : dN_ph / (dV dt dx) at x_grid[k]
      gdot_ic[i] : exact kernel-matched |dgamma/dt|_IC [s^-1] at g_grid[i]
      p_tgt_loss : total target photon energy consumed [erg cm^-3 s^-1]
    Computing gdot_ic from the discrete IC emission (eps1 - eps0) guarantees exact
    energy conservation between electrons, target photons, and IC photons!
    """
    nx = x_grid.shape[0]
    ng = g_grid.shape[0]
    Q_ic = np.zeros(nx)
    gdot_ic = np.zeros(ng)
    p_tgt_loss = 0.0
    dx_arr = x_grid * dlnx
    # Find active target bins
    max_n = 0.0
    for j in range(nx):
        val = n_ph_tot[j] * x_grid[j] * x_grid[j]
        if val > max_n:
            max_n = val
    if max_n <= 0.0:
        return Q_ic, gdot_ic, 0.0
    cutoff = max_n * 1e-10
    max_ne = 0.0
    for i in range(ng):
        if ne_bin[i] * g_grid[i] > max_ne:
            max_ne = ne_bin[i] * g_grid[i]
    ne_e_cut = max_ne * 1e-10

    for i in range(ng):
        g = g_grid[i]
        ne = ne_bin[i]
        if g <= 1.0001 or ne * g <= ne_e_cut:
            continue
        pref_i = 0.75 * mp.SIGMA_T * mp.C_LIGHT / (g * g)
        loss_e = 0.0
        for j in range(nx):
            nj = n_ph_tot[j]
            x0 = x_grid[j]
            if nj * x0 * x0 < cutoff:
                continue
            nj_dx0 = nj * dx_arr[j]
            Ge = 4.0 * x0 * g
            x1_max = Ge * g / (1.0 + Ge)
            if x1_max <= x0:
                continue
            x1_min = x0
            # Sum over output bins k with x0 < x_k < x1_max
            # Use exact energy-loss tracking: eps1 - eps0
            for k in range(j + 1, nx):
                x1 = x_grid[k]
                if x1 >= x1_max or x1 >= g:
                    break
                denom = Ge * (g - x1)
                q = x1 / denom
                q_min = 1.0 / (4.0 * g * g)
                if q < q_min or q > 1.0:
                    continue
                term = (
                    2.0 * q * math.log(q)
                    + (1.0 + 2.0 * q) * (1.0 - q)
                    + 0.5 * ((Ge * q) ** 2 / (1.0 + Ge * q)) * (1.0 - q)
                )
                if term <= 0.0:
                    continue
                # dN / (dt dx1) per electron
                rate_k = (pref_i / x0) * nj_dx0 * term
                Q_ic[k] += rate_k * ne
                r_dk = rate_k * dx_arr[k]
                loss_e += r_dk * (x1 - x0)
                p_tgt_loss += r_dk * ne * x0 * mp.ME_C2_ERG
        gdot_ic[i] = loss_e
    return Q_ic, gdot_ic, p_tgt_loss


@njit(cache=True)
def _apply_gg_absorption_and_pairs(n_ph_int, n_ph_ext, Q_ph_tot, x_grid, g_grid,
                                   dlnx, dlng, K_gg, t_esc_ph, esc_geom_sphere,
                                   include_gg_abs, include_cascades, aan_table,
                                   aan_y_min, aan_n):
    """
    Given total photon source Q_ph_tot[k] [cm^-3 s^-1 per dx], computes:
      - alpha_gg_int[k], alpha_gg_ext[k], alpha_gg[k] [cm^-1]
      - tau_gg[k] = alpha_gg[k] * c * t_esc_ph
      - n_ph_int_new[k] (steady-state internal photon density)
      - Q_ph_esc[k] (escaping photon emissivity)
      - Q_e_gg[i] (pair injection dN_e / (dV dt dgamma) counting e+ AND e-)
      - p_abs_int, p_abs_ext [erg cm^-3 s^-1] (internal & external energy absorbed into pairs)
    """
    nx = x_grid.shape[0]
    ng = g_grid.shape[0]
    alpha_int = np.zeros(nx)
    alpha_ext = np.zeros(nx)
    if include_gg_abs:
        for i in range(nx):
            ai = 0.0
            ae = 0.0
            for j in range(nx):
                kij = K_gg[i, j]
                if kij > 0.0:
                    ai += kij * n_ph_int[j]
                    ae += kij * n_ph_ext[j]
            alpha_int[i] = ai
            alpha_ext[i] = ae

    alpha_tot = alpha_int + alpha_ext
    tau_gg = alpha_tot * mp.C_LIGHT * t_esc_ph
    n_new = np.zeros(nx)
    Q_esc = np.zeros(nx)
    for i in range(nx):
        t = tau_gg[i]
        if t < 1e-10:
            f_esc = 1.0 - 0.5 * t
        elif esc_geom_sphere:
            # Exact uniform-sphere escape probability (Gould 1979 / Lightman & Zdziarski 1987):
            # P_esc(tau) = (3/(4 tau)) * [1 - 2/tau^2 + e^-tau (2/tau + 2/tau^2)]
            # Wait: check Gould tau_diam = 2*tau_R; here tau = alpha*R -> tau_d = 2*tau:
            td = 2.0 * t
            if td < 1e-3:
                f_esc = 1.0 - 0.375 * td + 0.1 * td * td
            else:
                f_esc = (1.5 / td) * (1.0 - 2.0 / (td * td) + math.exp(-td) * (2.0 / td + 2.0 / (td * td)))
        else:
            f_esc = 1.0 / (1.0 + t)
        Q_esc[i] = Q_ph_tot[i] * f_esc
        n_new[i] = Q_esc[i] * t_esc_ph

    Q_e_gg_bin = np.zeros(ng)
    p_abs_int = 0.0
    p_abs_ext = 0.0
    if include_gg_abs and include_cascades:
        dx_arr = x_grid * dlnx
        log_g0 = math.log(g_grid[0])
        for i in range(nx):
            xi = x_grid[i]
            ai = alpha_int[i]
            ae = alpha_ext[i]
            at = ai + ae
            if at <= 0.0:
                continue
            # Total internal photon absorption rate [cm^-3 s^-1] in bin i
            # Note: exact balance Q_abs_i = Q_ph_tot[i] - Q_esc[i]
            rate_abs_i = (Q_ph_tot[i] - Q_esc[i]) * dx_arr[i]
            if rate_abs_i <= 0.0:
                continue
            p_abs_int += rate_abs_i * xi * mp.ME_C2_ERG
            # Split across target bins j in proportion to K_gg[i,j] * (n_int[j] + n_ext[j])
            # (Note: for internal-internal absorption, count pair production ONCE per pair of
            #  destroyed photons: each absorption of photon i removes photon j with rate
            #  rate_abs_i * (K_gg[i,j]*n_int[j]/at) -> total energy added to pairs from
            #  internal photons equals p_abs_int, and from external photons equals
            #  sum_{i,j} rate_abs_i * (K_gg[i,j]*n_ext[j]/at) * x_j!)
            for j in range(nx):
                kij = K_gg[i, j]
                if kij <= 0.0:
                    continue
                nij_int = n_ph_int[j]
                nij_ext = n_ph_ext[j]
                if nij_int <= 0.0 and nij_ext <= 0.0:
                    continue
                xj = x_grid[j]
                frac_int = (kij * nij_int) / at
                frac_ext = (kij * nij_ext) / at
                # Only deposit pair energy weighted by exact photon removal:
                # Internal-internal: reaction rate R_ij = c * n_int[i] * dx_i * K_gg[i,j] * n_int[j]
                # removes BOTH i and j (contributing x_i + x_j -> 2*x_i when summed symmetrically over i,j!).
                # Using rate_pair_ij = 0.5 * rate_abs_i * frac_int + rate_abs_i * frac_ext
                # Wait: check total energy:
                #   sum_{i,j} (0.5 * rate_abs_i * frac_int) * (x_i + x_j)
                #   = sum_i 0.5*rate_abs_i*(ai/at)*x_i + sum_j 0.5*rate_abs_j*(aj/at)*x_j  (if exact n_int)
                # Slightly cleaner & exact to 1e-15 even before convergence:
                #   Every absorbed internal photon i produces (x_i / (x_i + x_j)) * 2 leptons
                #   sharing energy x_i, plus for external target j it drags in x_j!
                #   Wait: if i+j is symmetric, assigning weight (1 * x_i) from i and (1 * x_j) from ext j:
                #   Let pair_energy_from_i = rate_abs_i * frac_int * x_i   (exact internal sum = p_abs_int * ai/at!)
                #   Wait, internal photon i absorbed by external j ALSO loses x_i into the pair,
                #   plus pulls x_j from the external bath!
                e_pair_int = rate_abs_i * (frac_int * xi + frac_ext * xi)
                e_pair_ext = rate_abs_i * (frac_ext * xj)
                p_abs_ext += e_pair_ext * mp.ME_C2_ERG
                e_pair_tot = e_pair_int + e_pair_ext
                s_tot = xi + xj
                if s_tot <= 2.0 or e_pair_tot <= 0.0:
                    continue
                # Distribute pair energy symmetrically using AAN83 shape over [gmin, gmax]
                # For xi + xj ~ s_tot, mean energy per lepton is s_tot / 2.
                b = xi * xj
                disc = math.sqrt(max(0.0, 1.0 - 1.0 / b))
                y_lo = max(1.0 / s_tot, 0.5 * (1.0 - disc))
                y_hi = min(1.0 - 1.0 / s_tot, 0.5 * (1.0 + disc))
                if y_hi <= y_lo * 1.001 or (xi / xj > 1e-2 and xi / xj < 1e2 and b < 3.0):
                    # Narrow near-threshold symmetric split: deposit all energy at g = 0.5 * s_tot
                    g_mid = 0.5 * s_tot
                    if g_mid < g_grid[0]:
                        Q_e_gg_bin[0] += e_pair_tot / g_grid[0]
                    elif g_mid >= g_grid[ng - 1]:
                        Q_e_gg_bin[ng - 1] += e_pair_tot / g_grid[ng - 1]
                    else:
                        fidx = (math.log(g_mid) - log_g0) / dlng
                        idx = int(fidx)
                        if idx < 0:
                            idx = 0
                        elif idx >= ng - 1:
                            idx = ng - 2
                        # Energy-conserving two-bin split: w1*g[idx] + w2*g[idx+1] = g_mid
                        # and w1 + w2 = n_tot = e_pair_tot / g_mid
                        g1 = g_grid[idx]
                        g2 = g_grid[idx + 1]
                        frac = (g_mid - g1) / (g2 - g1)
                        n_tot = e_pair_tot / g_mid
                        Q_e_gg_bin[idx] += n_tot * (1.0 - frac)
                        Q_e_gg_bin[idx + 1] += n_tot * frac
                else:
                    # Sample exact AAN83 distribution on active electron bins
                    idx_lo = int(math.ceil((math.log(max(g_grid[0], y_lo * s_tot)) - log_g0) / dlng))
                    idx_hi = int(math.floor((math.log(min(g_grid[ng - 1], y_hi * s_tot)) - log_g0) / dlng))
                    if idx_lo < 0:
                        idx_lo = 0
                    if idx_hi >= ng:
                        idx_hi = ng - 1
                    if idx_hi <= idx_lo:
                        g_mid = 0.5 * s_tot
                        idx = min(max(idx_lo, 0), ng - 1)
                        Q_e_gg_bin[idx] += e_pair_tot / g_grid[idx]
                        continue
                    e_sum = 0.0
                    # Temporary stack-free two-pass for exact energy conservation
                    for m in range(idx_lo, idx_hi + 1):
                        gm = g_grid[m]
                        ym = gm / s_tot
                        wm = ym * (1.0 - ym)
                        if 4.0 * b * wm <= 1.0:
                            continue
                        val = (
                            (1.0 / wm) * math.log(4.0 * b * wm)
                            - 2.0 * b
                            + (b - 0.5) / wm
                            - (1.0 - 1.0 / b) / (4.0 * wm * wm)
                        )
                        if val > 0.0:
                            # dN_e / dln(gamma) = gm * dN_e / dgamma
                            e_sum += val * gm * gm
                    if e_sum <= 0.0:
                        g_mid = 0.5 * s_tot
                        fidx = (math.log(min(max(g_mid, g_grid[0]), g_grid[ng - 1])) - log_g0) / dlng
                        idx = min(max(int(fidx), 0), ng - 2)
                        g1 = g_grid[idx]
                        g2 = g_grid[idx + 1]
                        frac = (g_mid - g1) / (g2 - g1)
                        n_tot = e_pair_tot / g_mid
                        Q_e_gg_bin[idx] += n_tot * (1.0 - frac)
                        Q_e_gg_bin[idx + 1] += n_tot * frac
                    else:
                        norm = e_pair_tot / e_sum
                        for m in range(idx_lo, idx_hi + 1):
                            gm = g_grid[m]
                            ym = gm / s_tot
                            wm = ym * (1.0 - ym)
                            if 4.0 * b * wm <= 1.0:
                                continue
                            val = (
                                (1.0 / wm) * math.log(4.0 * b * wm)
                                - 2.0 * b
                                + (b - 0.5) / wm
                                - (1.0 - 1.0 / b) / (4.0 * wm * wm)
                            )
                            if val > 0.0:
                                Q_e_gg_bin[m] += norm * val * gm
    return alpha_int, alpha_ext, tau_gg, n_new, Q_esc, Q_e_gg_bin, p_abs_int, p_abs_ext


@njit(cache=True)
def _apply_ssa_opacity(n_e, g_grid, dlng, x_grid, S_e):
    """
    Exact synchrotron self-absorption coefficient alpha_SSA(x) [cm^-1]:
      alpha_SSA(nu') = -(1/(8 pi m_e nu'^2)) int P_syn(nu', g) * g^2 d/dg [n_e/g^2] dg
    Note: n_e is dN/(dV dg); S_e[k,i] is dN_ph/(dt dx) per electron = P_nu / (h x).
    So P_nu = h * x * S_e[k,i], and nu = x * m_e c^2 / h:
      alpha_SSA(x_k) = - h^3 / (8 pi m_e^3 c^4 x_k) * sum_i S_e[k,i] * g_i^2 * d(n_e/g^2)/dln(g) * dlng
    Check dimensions: h^3 / (m_e^3 c^4) [cm^3 s] * s^-1 * cm^-3 = cm^-1! Exact!
    """
    ng = g_grid.shape[0]
    nx = x_grid.shape[0]
    # Compute derivative of f = n_e / g^2 with respect to ln(g)
    f = np.zeros(ng)
    for i in range(ng):
        f[i] = n_e[i] / (g_grid[i] * g_grid[i])
    df_dlng = np.zeros(ng)
    for i in range(1, ng - 1):
        df_dlng[i] = (f[i + 1] - f[i - 1]) / (2.0 * dlng)
    if ng >= 2:
        df_dlng[0] = (f[1] - f[0]) / dlng
        df_dlng[ng - 1] = (f[ng - 1] - f[ng - 2]) / dlng
    weight = np.zeros(ng)
    for i in range(ng):
        weight[i] = g_grid[i] * g_grid[i] * df_dlng[i] * dlng
    pref = (mp.H_PLANCK ** 3) / (8.0 * math.pi * (mp.M_E ** 3) * (mp.C_LIGHT ** 4))
    alpha_ssa = np.zeros(nx)
    for k in range(nx):
        xk = x_grid[k]
        if xk > 1e-2:  # SSA completely negligible above ~5 keV
            break
        acc = 0.0
        for i in range(ng):
            sk = S_e[k, i]
            if sk > 0.0:
                acc += sk * weight[i]
        val = -(pref / xk) * acc
        if val > 0.0:
            alpha_ssa[k] = val
    return alpha_ssa


@njit(cache=True)
def _compute_photohadronic(np_bin, gp_grid, n_ph_tot, x_grid, dlnx,
                           g_grid, dlng, rhos1, s1, d1, B1, rhos2, t2, rhos3, t3,
                           include_bh, include_pg, bh_broad):
    """
    Computes Bethe-Heitler AND Kelner & Aharonian (2008) photopion production:
    Returns:
      gdot_p_bh[j]    : |dgamma_p/dt|_BH [s^-1]
      gdot_p_pg[j]    : |dgamma_p/dt|_pg [s^-1] (exact energy-matched to secondaries!)
      Q_e_bh_bin[i]   : e+/e- injection [cm^-3 s^-1 per bin] from BH
      Q_e_pg_bin[i]   : e+/e- injection [cm^-3 s^-1 per bin] from pi+-
      Q_ph_pi0[k]     : gamma-ray emissivity [cm^-3 s^-1 per dx] from pi0
      Q_nu_mu[k]      : numu + numubar emissivity [cm^-3 s^-1 per dx] (x_nu = E_nu/m_e c^2)
      Q_nu_e[k]       : nue + nuebar emissivity [cm^-3 s^-1 per dx]
      p_pg_loss_raw   : raw KA08 secondary energy power [erg cm^-3 s^-1]
      p_bh_loss       : CZS92 BH energy loss power [erg cm^-3 s^-1]
      max_rho_pg      : max eta/eta_0 encountered (flags extrapolation past KA08 rho=100)
    """
    np_n = gp_grid.shape[0]
    nx = x_grid.shape[0]
    ng = g_grid.shape[0]
    gdot_p_bh = np.zeros(np_n)
    gdot_p_pg = np.zeros(np_n)
    Q_e_bh_bin = np.zeros(ng)
    Q_e_pg_bin = np.zeros(ng)
    Q_ph_pi0 = np.zeros(nx)
    Q_nu_mu = np.zeros(nx)
    Q_nu_e = np.zeros(nx)
    p_bh_loss = 0.0
    p_pg_loss = 0.0
    max_rho_pg = 0.0

    # Active target photon indices
    max_u = 0.0
    for m in range(nx):
        u = n_ph_tot[m] * x_grid[m] * x_grid[m]
        if u > max_u:
            max_u = u
    if max_u <= 0.0:
        return gdot_p_bh, gdot_p_pg, Q_e_bh_bin, Q_e_pg_bin, Q_ph_pi0, Q_nu_mu, Q_nu_e, 0.0, 0.0, 0.0
    u_cut = max_u * 1e-8
    dx_arr = x_grid * dlnx
    log_g0 = math.log(g_grid[0])
    log_x0 = math.log(x_grid[0])
    mp_me = mp.M_P / mp.M_E
    bh_pref = (3.0 / (8.0 * math.pi)) * mp.ALPHA_FS * mp.SIGMA_T * mp.C_LIGHT * mp.ME_OVER_MP

    max_np = 0.0
    for j in range(np_n):
        e_j = np_bin[j] * gp_grid[j]
        if e_j > max_np:
            max_np = e_j
    if max_np <= 0.0:
        return gdot_p_bh, gdot_p_pg, Q_e_bh_bin, Q_e_pg_bin, Q_ph_pi0, Q_nu_mu, Q_nu_e, 0.0, 0.0, 0.0
    np_cut = max_np * 1e-7

    for j in range(np_n):
        gp = gp_grid[j]
        npj = np_bin[j]
        if npj * gp < np_cut or gp <= 1.0:
            continue
        # ---------------- Bethe-Heitler ----------------
        if include_bh:
            gd_bh = 0.0
            for m in range(nx):
                xm = x_grid[m]
                if xm > 10.0:  # target photon number density negligible above 5 MeV
                    break
                if n_ph_tot[m] * xm * xm < u_cut:
                    continue
                kappa = 2.0 * gp * xm
                if kappa <= 2.0:
                    continue
                phi = mp.bh_phi_czs92(kappa)
                d_rate = bh_pref * n_ph_tot[m] * phi / kappa * dlnx  # contributes to |dgamma_p/dt|
                gd_bh += d_rate
                e_bh_bin = d_rate * npj * mp_me  # in units of m_e c^2 per cm^3 s
                if e_bh_bin <= 0.0:
                    continue
                if not bh_broad:
                    # Narrow threshold-peaked injection at gamma_e = gamma_p
                    g_tgt = min(max(gp, g_grid[0]), g_grid[ng - 1])
                    fidx = (math.log(g_tgt) - log_g0) / dlng
                    idx = min(max(int(fidx), 0), ng - 2)
                    g1 = g_grid[idx]
                    g2 = g_grid[idx + 1]
                    frac = (g_tgt - g1) / (g2 - g1)
                    nt = e_bh_bin / g_tgt
                    Q_e_bh_bin[idx] += nt * (1.0 - frac)
                    Q_e_bh_bin[idx + 1] += nt * frac
                else:
                    # Broad kinematic BH pair distribution over exact KA08 Eq. (64) domain:
                    # gamma_e in [gp*(k-1-s), gp*(k-1+s)], peaking smoothly near gamma_p
                    # with asymmetric log-flat tail for kappa >> 2 (matching Blumenthal 1970 /
                    # KA08 Fig. 12 qualitative shape), exactly normalized to e_bh_bin!
                    s_k = math.sqrt(kappa * (kappa - 2.0))
                    # Cancellation-free: (k-1-s) = 1 / (k-1+s)
                    kp_s = kappa - 1.0 + s_k
                    g_lo = max(g_grid[0], gp / kp_s)
                    g_hi = min(g_grid[ng - 1], min(gp * kp_s, gp * mp_me))
                    idx_lo = int(math.ceil((math.log(g_lo) - log_g0) / dlng))
                    idx_hi = int(math.floor((math.log(g_hi) - log_g0) / dlng))
                    if idx_lo < 0:
                        idx_lo = 0
                    if idx_hi >= ng:
                        idx_hi = ng - 1
                    if idx_hi <= idx_lo:
                        idx = min(max(idx_lo, 0), ng - 1)
                        Q_e_bh_bin[idx] += e_bh_bin / g_grid[idx]
                    else:
                        # Log-normal centered slightly above ln(gp) with width growing with ln(kappa/2)
                        # (at kappa->2, width -> 0 -> delta at gp; at kappa=100, sigma ~ 1.4)
                        mu_ln = math.log(gp) + 0.35 * math.log(kappa / 2.0)
                        sig_ln = 0.25 + 0.45 * math.log(kappa / 2.0)
                        if sig_ln > 1.8:
                            sig_ln = 1.8
                        inv2s2 = 0.5 / (sig_ln * sig_ln)
                        esum = 0.0
                        for i in range(idx_lo, idx_hi + 1):
                            gi = g_grid[i]
                            dl = math.log(gi) - mu_ln
                            # dN/dlng ~ exp(-dl^2/(2 sig^2))
                            w_i = math.exp(-dl * dl * inv2s2)
                            esum += w_i * gi
                        if esum <= 0.0:
                            idx = min(max(idx_lo, 0), ng - 1)
                            Q_e_bh_bin[idx] += e_bh_bin / g_grid[idx]
                        else:
                            norm = e_bh_bin / esum
                            for i in range(idx_lo, idx_hi + 1):
                                gi = g_grid[i]
                                dl = math.log(gi) - mu_ln
                                Q_e_bh_bin[i] += norm * math.exp(-dl * dl * inv2s2)
            gdot_p_bh[j] = gd_bh
            p_bh_loss += gd_bh * npj * mp.MP_C2_ERG

        # ---------------- Photopion (KA08 Tables 1-3) ----------------
        if include_pg:
            # KA08 Eq. (10): eta = 4 * eps * E_p / (m_p^2 c^4) = 4 * x * gp * (m_e / m_p)
            ep_in_me = gp * mp_me  # E_p / (m_e c^2)
            pg_energy_j = 0.0
            for m in range(nx):
                xm = x_grid[m]
                if xm > 100.0:  # target photon number density negligible above 50 MeV (KA08 validity eps << m_pi)
                    break
                if n_ph_tot[m] * xm * xm < u_cut:
                    continue
                eta = 4.0 * xm * gp * mp.ME_OVER_MP
                if eta <= mp.ETA0_PI0:
                    continue
                rho_g = eta / mp.ETA0_PI0
                if rho_g > max_rho_pg:
                    max_rho_pg = rho_g
                weight_jm = npj * n_ph_tot[m] * dx_arr[m]
                # 1. Gamma rays (pi0 decay) — hoist KA08 interp out of inner k loop!
                xm_g, xp_g = mp._ka08_xpm_single(eta, mp.R_PI0)
                if xp_g > xm_g and xm_g > 0.0:
                    rho_g_val = eta / mp.ETA0_PI0
                    sg, dg, Bg = mp._interp_ka08(rho_g_val, rhos1, s1, d1, B1)
                    if Bg > 0.0:
                        psi_g = 2.5 + 0.4 * math.log(rho_g_val)
                        k_hi = int(math.floor((math.log(min(x_grid[nx - 1], xp_g * ep_in_me)) - log_x0) / dlnx))
                        k_lo = int(math.ceil((math.log(max(x_grid[0], 1e-4 * xm_g * ep_in_me)) - log_x0) / dlnx))
                        k_lo = max(0, k_lo)
                        k_hi = min(nx - 1, k_hi)
                        w_inv_ep = weight_jm / ep_in_me
                        for k in range(k_lo, k_hi + 1):
                            xs = x_grid[k] / ep_in_me
                            phi = mp._ka08_phi_eval(xs, xm_g, xp_g, sg, dg, Bg, psi_g)
                            if phi > 0.0:
                                val = w_inv_ep * phi
                                Q_ph_pi0[k] += val
                                pg_energy_j += val * dx_arr[k] * x_grid[k]
                # 2. Leptons (if above charged-pion threshold) — hoist ALL KA08 interps!
                if eta > mp.ETA0_PIP:
                    xm0, xp0 = mp._ka08_xpm_single(eta, mp.R_PIP)
                    if xp0 > xm0 and xm0 > 0.0:
                        rho_l = eta / mp.ETA0_PIP
                        psi_l = 2.5 + 1.4 * math.log(rho_l)
                        xm_std = 0.25 * xm0
                        xp_std = xp0
                        xm_numu = 0.427 * xm0
                        if rho_l < 2.14:
                            xp_numu = 0.427 * xp0
                        elif rho_l < 10.0:
                            xp_numu = (0.427 + 0.0729 * (rho_l - 2.14)) * xp0
                        else:
                            xp_numu = xp0
                        s_ep, d_ep, B_ep = mp._interp_ka08(rho_l, rhos2, t2[:, 1], t2[:, 2], t2[:, 3])
                        s_nb, d_nb, B_nb = mp._interp_ka08(rho_l, rhos2, t2[:, 4], t2[:, 5], t2[:, 6])
                        s_nm, d_nm, B_nm = mp._interp_ka08(rho_l, rhos2, t2[:, 7], t2[:, 8], t2[:, 9])
                        s_ne, d_ne, B_ne = mp._interp_ka08(rho_l, rhos2, t2[:, 10], t2[:, 11], t2[:, 12])
                        has_2pi = rho_l > 2.14
                        xm2, xp2 = 0.0, 0.0
                        psi_2 = 0.0
                        s_em = d_em = B_em = s_neb = d_neb = B_neb = 0.0
                        if has_2pi:
                            xm2_0, xp2_0 = mp._ka08_xpm_double(eta, mp.R_PIP)
                            if xp2_0 > xm2_0 and xm2_0 > 0.0:
                                xm2 = 0.5 * xm2_0
                                xp2 = xp2_0
                                psi_2 = 6.0 * (1.0 - math.exp(1.5 * (4.0 - rho_l))) if rho_l > 4.0 else 0.0
                                s_em, d_em, B_em = mp._interp_ka08(rho_l, rhos3, t3[:, 1], t3[:, 2], t3[:, 3])
                                s_neb, d_neb, B_neb = mp._interp_ka08(rho_l, rhos3, t3[:, 4], t3[:, 5], t3[:, 6])
                            else:
                                has_2pi = False
                        w_inv_ep = weight_jm / ep_in_me
                        k_hi = int(math.floor((math.log(min(x_grid[nx - 1], xp0 * ep_in_me)) - log_x0) / dlnx))
                        k_lo = int(math.ceil((math.log(max(x_grid[0], 1e-4 * xm0 * ep_in_me)) - log_x0) / dlnx))
                        k_lo = max(0, k_lo)
                        k_hi = min(nx - 1, k_hi)
                        for k in range(k_lo, k_hi + 1):
                            xs = x_grid[k] / ep_in_me
                            p_numub = mp._ka08_phi_eval(xs, xm_std, xp_std, s_nb, d_nb, B_nb, psi_l)
                            p_numu = mp._ka08_phi_eval(xs, xm_numu, xp_numu, s_nm, d_nm, B_nm, psi_l)
                            p_nue = mp._ka08_phi_eval(xs, xm_std, xp_std, s_ne, d_ne, B_ne, psi_l)
                            p_nueb = mp._ka08_phi_eval(xs, xm2, xp2, s_neb, d_neb, B_neb, psi_2) if has_2pi else 0.0
                            v_mu = w_inv_ep * (p_numu + p_numub)
                            v_e = w_inv_ep * (p_nue + p_nueb)
                            if v_mu > 0.0:
                                Q_nu_mu[k] += v_mu
                                pg_energy_j += v_mu * dx_arr[k] * x_grid[k]
                            if v_e > 0.0:
                                Q_nu_e[k] += v_e
                                pg_energy_j += v_e * dx_arr[k] * x_grid[k]
                        # Secondary e+ and e-
                        i_hi = int(math.floor((math.log(min(g_grid[ng - 1], xp0 * ep_in_me)) - log_g0) / dlng))
                        i_lo = int(math.ceil((math.log(max(g_grid[0], 1e-4 * xm0 * ep_in_me)) - log_g0) / dlng))
                        i_lo = max(0, i_lo)
                        i_hi = min(ng - 1, i_hi)
                        for i in range(i_lo, i_hi + 1):
                            gi = g_grid[i]
                            xs = gi / ep_in_me
                            p_ep = mp._ka08_phi_eval(xs, xm_std, xp_std, s_ep, d_ep, B_ep, psi_l)
                            p_em = mp._ka08_phi_eval(xs, xm2, xp2, s_em, d_em, B_em, psi_2) if has_2pi else 0.0
                            if p_ep + p_em > 0.0:
                                vb = w_inv_ep * (p_ep + p_em) * gi * dlng
                                Q_e_pg_bin[i] += vb
                                pg_energy_j += vb * gi
            # Exact energy-matched proton cooling rate from p-gamma
            if pg_energy_j > 0.0:
                gdot_p_pg[j] = pg_energy_j / (npj * mp_me)
                p_pg_loss += pg_energy_j * mp.ME_C2_ERG

    return (gdot_p_bh, gdot_p_pg, Q_e_bh_bin, Q_e_pg_bin,
            Q_ph_pi0, Q_nu_mu, Q_nu_e, p_pg_loss, p_bh_loss, max_rho_pg)


@njit(cache=True)
def _solve_steady_cooling_upwind(Q_bin, g_grid, gdot_cool, t_esc):
    """
    Exact particle-number- and energy-conserving implicit upwind steady-state solver
    for pure cooling + escape:
      N_i = (Q_bin[i] + r_{i+1} N_{i+1}) / (r_i + 1/t_esc[i])
    with r_i = gdot_cool[i] / (g_grid[i] - g_grid[i-1]), r_0 = 0, N_{n} = 0.
    Guarantees:
      sum(N_i / t_esc[i]) == sum(Q_bin[i])                to ~1e-15
      sum(gdot_cool[i]*N_i) + sum(g_i*N_i/t_esc[i]) == sum(g_i*Q_bin[i]) to ~1e-15
    """
    n = g_grid.shape[0]
    N_bin = np.zeros(n)
    r = np.zeros(n)
    for i in range(1, n):
        dg = g_grid[i] - g_grid[i - 1]
        if dg > 0.0 and gdot_cool[i] > 0.0:
            r[i] = gdot_cool[i] / dg
    incoming = 0.0
    for i in range(n - 1, -1, -1):
        denom = r[i] + 1.0 / t_esc[i]
        Ni = (Q_bin[i] + incoming) / denom
        N_bin[i] = Ni
        incoming = r[i] * Ni
    return N_bin


# ---------------------------------------------------------------------------
# External radiation fields (matching Rodrigues+ 2024, arXiv:2307.13024 Sec 2.3)
# ---------------------------------------------------------------------------
def build_external_photon_field(params: BlazarParams, x_grid, dlnx):
    """
    Returns comoving external photon density n_ext(x) [cm^-3 per dx] in the blob
    rest frame for BLR (Ly-alpha, HeII, Thomson-scattered Shakura-Sunyaev disk)
    and dusty torus (500 K blackbody), following Rodrigues+ (2024) Eq. (1) and
    Ghisellini & Tavecchio (2009) geometric dilution outside R_BLR / R_torus.
    """
    n_ext = np.zeros_like(x_grid)
    if params.R_diss <= 0.0 or params.L_disk <= 0.0:
        return n_ext, {"u_BLR_prime": 0.0, "u_torus_prime": 0.0, "delta_BLR": 0.0, "delta_torus": 0.0}

    L_d = params.L_disk
    G = params.Gamma_b
    beta_b = math.sqrt(max(0.0, 1.0 - 1.0 / (G * G)))
    R_BLR = 1.0e17 * math.sqrt(L_d / 1.0e45)
    R_torus = 2.5e18 * math.sqrt(L_d / 1.0e45)

    def rel_doppler(r_diss, r_ext):
        # Inside shell: delta_rel = Gamma_b (Eq. 1 of Rodrigues+ 2024)
        if r_diss <= r_ext:
            return G
        # Outside shell: Ghisellini & Tavecchio (2009) Eq. (17)-(19) dilution
        # mu_max = sqrt(1 - (r_ext / r_diss)^2) -> effective Doppler squared
        # f_dil = (1 / (3 * (r_diss/r_ext)^2))? More accurately:
        # u'(r) = (17/12) G^2 u_0 inside; outside thin shell at distance r:
        # angle cos theta = r / sqrt(r^2 + r_ext^2), and solid angle ~ (r_ext/r)^2
        mu = 1.0 / math.sqrt(1.0 + (r_ext / r_diss) ** 2)
        # Piecewise thin-shell drop outside r_ext (matches Rodrigues+ 2024 qualitative
        # geometry; NOTE: discontinuous across r_diss = r_ext — 12.14x jump in u'_BLR
        # between 1.00 and 1.01 R_BLR for Gamma=27.8, and omits GT09's 17/12 interior factor).
        d_eff = G * (1.0 - beta_b * mu)
        return d_eff * (r_ext / r_diss)

    d_BLR = rel_doppler(params.R_diss, R_BLR)
    d_torus = rel_doppler(params.R_diss, R_torus)
    # Wait: energy density scales as d_rel^2 * L / (4 pi R^2 c), and photon energy boosts by ~ d_boost
    # For r_diss <= R_BLR, photon energy boosts by G; for r_diss > R_BLR, photons catch up less frontally.
    mu_BLR = 1.0 / math.sqrt(1.0 + (R_BLR / params.R_diss) ** 2) if params.R_diss > R_BLR else 0.0
    mu_tor = 1.0 / math.sqrt(1.0 + (R_torus / params.R_diss) ** 2) if params.R_diss > R_torus else 0.0
    boost_BLR = G if params.R_diss <= R_BLR else max(1.0 / G, G * (1.0 - beta_b * mu_BLR))
    boost_tor = G if params.R_diss <= R_torus else max(1.0 / G, G * (1.0 - beta_b * mu_tor))

    def add_gaussian_line(E_eV, L_line, R_ext, d_rel, boost, frac_width=0.05):
        u_prime = (d_rel * d_rel * L_line) / (4.0 * math.pi * R_ext * R_ext * mp.C_LIGHT)
        xc = (boost * E_eV) / mp.ME_C2_EV
        sig = frac_width * xc
        prof = np.exp(-0.5 * ((x_grid - xc) / sig) ** 2)
        integ = np.trapezoid(prof * x_grid, x_grid)
        if integ > 0.0:
            n_ext[:] += (u_prime / mp.ME_C2_ERG) * (prof / integ)
        return u_prime

    u_blr = 0.0
    # BLR Ly-alpha (10.2 eV) and He II (40.8 eV)
    u_blr += add_gaussian_line(10.2, params.xi_BLR_Lya * L_d, R_BLR, d_BLR, boost_BLR, 0.05)
    u_blr += add_gaussian_line(40.8, params.xi_BLR_HeII * L_d, R_BLR, d_BLR, boost_BLR, 0.05)

    # Thomson-scattered accretion disk (multi-temperature Shakura-Sunyaev approximation)
    # R_in = 3 R_S = 6 G M / c^2; peak T ~ (3 G M Mdot / (8 pi sigma_SB R_in^3))^(1/4)
    G_grav = 6.67430e-8
    M_sun = 1.98847e33
    sigma_SB = 5.670374419e-5
    R_in = 6.0 * G_grav * params.M_BH * M_sun / (mp.C_LIGHT ** 2)
    eta_acc = 0.1
    Mdot = L_d / (eta_acc * mp.C_LIGHT ** 2)
    T_max = (3.0 * G_grav * params.M_BH * M_sun * Mdot / (8.0 * math.pi * sigma_SB * R_in ** 3)) ** 0.25 * 0.488
    E_disk_pk = 2.82 * mp.K_BOLTZ * T_max / mp.EV_TO_ERG
    # Simple diluted BB approximation to SS disk peaking at E_disk_pk (0.01 L_disk)
    u_sc_disk = (d_BLR * d_BLR * params.xi_BLR_disk * L_d) / (4.0 * math.pi * R_BLR * R_BLR * mp.C_LIGHT)
    x_kT_d = (boost_BLR * mp.K_BOLTZ * T_max) / mp.ME_C2_ERG
    arg_d = np.clip(x_grid / max(x_kT_d, 1e-30), 1e-30, 500.0)
    bb_d = (x_grid ** 2) / np.expm1(arg_d)
    bb_d[x_grid / max(x_kT_d, 1e-30) > 500.0] = 0.0
    int_d = np.trapezoid(bb_d * x_grid, x_grid)
    if int_d > 0.0:
        n_ext += (u_sc_disk / mp.ME_C2_ERG) * (bb_d / int_d)
    u_blr += u_sc_disk

    # Dusty torus (500 K blackbody, covering factor xi_torus)
    L_tor = params.xi_torus * L_d
    u_tor = (d_torus * d_torus * L_tor) / (4.0 * math.pi * R_torus * R_torus * mp.C_LIGHT)
    x_kT_t = (boost_tor * mp.K_BOLTZ * params.T_torus) / mp.ME_C2_ERG
    arg_t = np.clip(x_grid / max(x_kT_t, 1e-30), 1e-30, 500.0)
    bb_t = (x_grid ** 2) / np.expm1(arg_t)
    bb_t[x_grid / max(x_kT_t, 1e-30) > 500.0] = 0.0
    int_t = np.trapezoid(bb_t * x_grid, x_grid)
    if int_t > 0.0:
        n_ext += (u_tor / mp.ME_C2_ERG) * (bb_t / int_t)

    return n_ext, {
        "R_BLR": R_BLR,
        "R_torus": R_torus,
        "u_BLR_prime": float(u_blr),
        "u_torus_prime": float(u_tor),
        "delta_BLR": float(d_BLR),
        "delta_torus": float(d_torus),
        "boost_BLR": float(boost_BLR),
        "boost_torus": float(boost_tor),
        "T_disk_eV": float(E_disk_pk),
    }


# ---------------------------------------------------------------------------
# Primary injection helper
# ---------------------------------------------------------------------------
def powerlaw_injection(g_grid, dlng, L_inj, V_blob, mass_erg, g_min, g_max, alpha, cutoff_exp=True):
    """
    Returns Q_bin[i] [cm^-3 s^-1 per bin] such that
      V_blob * mass_erg * sum_i (g_grid[i] * Q_bin[i]) == L_inj [erg/s].
    """
    if L_inj <= 0.0 or g_max <= g_min:
        return np.zeros_like(g_grid)
    shape = np.zeros_like(g_grid)
    m = g_grid >= g_min
    if cutoff_exp:
        shape[m] = (g_grid[m] ** (-alpha)) * np.exp(-g_grid[m] / g_max)
        # Hard cap at 20 * g_max to avoid overflow/underflow tail waste
        shape[g_grid > 20.0 * g_max] = 0.0
    else:
        m = m & (g_grid <= g_max)
        shape[m] = g_grid[m] ** (-alpha)
    # Bin-integrated number ~ shape * g * dlng
    q_rel = shape * g_grid * dlng
    norm_e = V_blob * mass_erg * np.sum(q_rel * g_grid)
    if norm_e <= 0.0:
        return np.zeros_like(g_grid)
    return q_rel * (L_inj / norm_e)


# ---------------------------------------------------------------------------
# Main Solver Class (caches heavy geometry-independent matrices!)
# ---------------------------------------------------------------------------
class LepHadSolver:
    def __init__(self, cfg: SolverConfig = None):
        self.cfg = cfg if cfg is not None else SolverConfig()
        c = self.cfg
        self.g_grid = np.geomspace(10**c.log_ge_min, 10**c.log_ge_max,
                                   int(round((c.log_ge_max - c.log_ge_min) * c.n_dec_e)) + 1)
        self.gp_grid = np.geomspace(10**c.log_gp_min, 10**c.log_gp_max,
                                    int(round((c.log_gp_max - c.log_gp_min) * c.n_dec_p)) + 1)
        self.x_grid = np.geomspace(10**c.log_x_min, 10**c.log_x_max,
                                   int(round((c.log_x_max - c.log_x_min) * c.n_dec_ph)) + 1)
        self.dlng = math.log(self.g_grid[1] / self.g_grid[0])
        self.dlngp = math.log(self.gp_grid[1] / self.gp_grid[0])
        self.dlnx = math.log(self.x_grid[1] / self.x_grid[0])

        # Load KA08 tables once
        t1, t2, t3 = mp.load_ka08_tables()
        self.rhos1 = np.ascontiguousarray(t1[:, 0])
        self.s1 = np.ascontiguousarray(t1[:, 1])
        self.d1 = np.ascontiguousarray(t1[:, 2])
        self.B1 = np.ascontiguousarray(t1[:, 3])
        self.rhos2 = np.ascontiguousarray(t2[:, 0])
        self.t2 = np.ascontiguousarray(t2)
        self.rhos3 = np.ascontiguousarray(t3[:, 0])
        self.t3 = np.ascontiguousarray(t3)

        # Build exact Gould & Schreder gamma-gamma opacity matrix once
        self.K_gg = mp.build_gg_opacity_matrix(self.x_grid, self.dlnx, mp._GL_X, mp._GL_W)
        self._dummy_aan = np.zeros(2)

    def _compute_escape_times(self, params: BlazarParams):
        c = self.cfg
        t_adv = c.t_esc_factor * params.R_blob / mp.C_LIGHT
        t_esc_ph = t_adv
        t_esc_e = np.full_like(self.g_grid, t_adv)
        if c.escape_mode == "advective":
            t_esc_p = np.full_like(self.gp_grid, t_adv)
        elif c.escape_mode in ("bohm", "kolmogorov"):
            # Larmor radius r_L = gamma_p m_p c^2 / (e B)
            r_L = (self.gp_grid * mp.MP_C2_ERG) / (mp.E_CHARGE * max(params.B, 1e-12))
            if c.escape_mode == "bohm":
                # D_B = (1/3) eta_B r_L c; t_diff = R^2 / (2 D_B) = 3 R^2 / (2 eta_B r_L c)
                t_diff = 3.0 * (params.R_blob ** 2) / (2.0 * c.eta_B * r_L * mp.C_LIGHT)
            else:
                # Kolmogorov: D(E) = D_B(E_coh) * (E/E_coh)^(1/3) with coherence scale l_c = 0.1 * R_blob
                l_c = 0.1 * params.R_blob
                E_coh_g = mp.E_CHARGE * max(params.B, 1e-12) * l_c / mp.MP_C2_ERG
                D_coh = (1.0 / 3.0) * c.eta_B * l_c * mp.C_LIGHT
                D_E = D_coh * (self.gp_grid / max(E_coh_g, 1.0)) ** (1.0 / 3.0)
                t_diff = (params.R_blob ** 2) / (2.0 * D_E)
            # Combine advection and diffusion (and cap below at light-crossing causality R'/c)
            t_esc_p = np.maximum(t_adv, 1.0 / (1.0 / (10.0 * t_adv) + 1.0 / t_diff))
            # Wait: more physically, advective escape is along the jet at t_adv, while
            # diffusive escape competes with advection: t_esc^-1 = t_adv^-1 + t_diff^-1
            # only if t_diff >= R'/c! So use t_esc_p = min(t_adv, max(R'/c, t_diff))?
            # Wait: with advective background t_adv_bg (say 10 R'/c or R'/c), diffusive trapping
            # makes low-E protons stay LONGER than R'/c (t_esc ~ min(t_adv_bg, max(R'/c, t_diff)))!
            # That's the exact physical distinction from ballistic t_esc = R'/c!
            t_esc_p = np.minimum(10.0 * t_adv, np.maximum(t_adv, t_diff))
        else:
            raise ValueError(f"Unknown escape_mode: {c.escape_mode}")
        return t_esc_e, t_esc_p, t_esc_ph

    def solve(self, params: BlazarParams, record_components=True):
        c = self.cfg
        V_blob = (4.0 / 3.0) * math.pi * (params.R_blob ** 3)
        u_B = (params.B ** 2) / (8.0 * math.pi)
        t_esc_e, t_esc_p, t_esc_ph = self._compute_escape_times(params)
        t_ad = params.R_blob / mp.C_LIGHT

        # Synchrotron matrices for this B
        S_e = _build_synch_matrix(self.g_grid, self.x_grid, self.dlnx, params.B, 1.0)
        gdot_e_syn = (4.0 / 3.0) * mp.SIGMA_T * mp.C_LIGHT * u_B / mp.ME_C2_ERG * np.maximum(self.g_grid**2 - 1.0, 0.0)
        if c.include_psyn and params.L_p > 0.0:
            S_p = _build_synch_matrix(self.gp_grid, self.x_grid, self.dlnx, params.B, mp.ME_OVER_MP)
            gdot_p_syn = (4.0 / 3.0) * mp.SIGMA_T * mp.C_LIGHT * u_B / mp.MP_C2_ERG * (mp.ME_OVER_MP**2) * np.maximum(self.gp_grid**2 - 1.0, 0.0)
        else:
            S_p = None
            gdot_p_syn = np.zeros_like(self.gp_grid)

        # Primary injections
        Q_e_pri_bin = powerlaw_injection(
            self.g_grid, self.dlng, params.L_e, V_blob, mp.ME_C2_ERG,
            params.gamma_e_min, params.gamma_e_max, params.alpha_e, params.cutoff_exp,
        )
        Q_p_pri_bin = powerlaw_injection(
            self.gp_grid, self.dlngp, params.L_p, V_blob, mp.MP_C2_ERG,
            params.gamma_p_min, params.gamma_p_max, params.alpha_p, params.cutoff_exp,
        )

        # External photon field
        if c.include_ext and params.R_diss > 0.0 and params.L_disk > 0.0:
            n_ph_ext, ext_info = build_external_photon_field(params, self.x_grid, self.dlnx)
        else:
            n_ph_ext = np.zeros_like(self.x_grid)
            ext_info = {"u_BLR_prime": 0.0, "u_torus_prime": 0.0, "delta_BLR": 0.0, "delta_torus": 0.0}

        # Adiabatic cooling terms (optional)
        gdot_e_ad = (self.g_grid / t_ad) if c.include_adiabatic else np.zeros_like(self.g_grid)
        gdot_p_ad = (self.gp_grid / t_ad) if c.include_adiabatic else np.zeros_like(self.gp_grid)

        # Initial guess: primary electrons cooled by synchrotron + external IC, no internal cascade
        n_ph_int = np.zeros_like(self.x_grid)
        Q_e_gg_bin = np.zeros_like(self.g_grid)
        Q_e_bh_bin = np.zeros_like(self.g_grid)
        Q_e_pg_bin = np.zeros_like(self.g_grid)
        Q_ph_pi0 = np.zeros_like(self.x_grid)
        Q_ph_psyn = np.zeros_like(self.x_grid)
        Q_nu_mu = np.zeros_like(self.x_grid)
        Q_nu_e = np.zeros_like(self.x_grid)
        gdot_e_ic = np.zeros_like(self.g_grid)
        gdot_p_bh = np.zeros_like(self.gp_grid)
        gdot_p_pg = np.zeros_like(self.gp_grid)
        tau_gg = np.zeros_like(self.x_grid)
        alpha_ssa = np.zeros_like(self.x_grid)
        tau_ssa = np.zeros_like(self.x_grid)
        p_tgt_loss = 0.0
        p_abs_int = 0.0
        p_abs_ext = 0.0
        p_bh_loss = 0.0
        p_pg_loss = 0.0
        max_rho_pg = 0.0

        ne_bin = np.zeros_like(self.g_grid)
        np_bin = np.zeros_like(self.gp_grid)
        n_iter = 0
        rel_diff = 1.0
        prev_rel_diff = 1e99
        eff_damp = c.damping
        prev_d_ph = 1.0
        prev_d_ph_soft = 1.0
        soft_mask = self.x_grid <= 100.0
        did_final_ph = False
        bh_broad = (c.bh_shape == "broad_ka08")
        esc_sphere = (c.esc_geom == "sphere")
        dx_arr = self.x_grid * self.dlnx

        for it in range(1, c.max_iter + 1):
            n_iter = it
            n_ph_tot = n_ph_int + n_ph_ext

            # 1. Solve protons with current photon field
            if params.L_p > 0.0:
                if it == 1:
                    # First pass: synchrotron + adiabatic only
                    np_bin_new = _solve_steady_cooling_upwind(
                        Q_p_pri_bin, self.gp_grid, gdot_p_syn + gdot_p_ad, t_esc_p
                    )
                else:
                    np_bin_new = _solve_steady_cooling_upwind(
                        Q_p_pri_bin, self.gp_grid, gdot_p_syn + gdot_p_bh + gdot_p_pg + gdot_p_ad, t_esc_p
                    )
                if it == 1:
                    np_bin = np_bin_new
                else:
                    np_bin = (1.0 - c.damping) * np_bin + c.damping * np_bin_new

                # Only recompute expensive photohadronic double integral when soft target
                # photon field (x <= 100, ~<=50 MeV) shifts by >1e-3, plus early iters and
                # one exact final check before declaring convergence!
                recompute_ph = (
                    (it <= 2)
                    or (prev_d_ph_soft > 1e-2)
                    or (it % 10 == 0)
                    or ((rel_diff < c.tol * 5.0) and (not did_final_ph))
                )
                if recompute_ph:
                    if rel_diff < c.tol * 5.0:
                        did_final_ph = True
                    (gdot_p_bh, gdot_p_pg, Q_e_bh_bin_n, Q_e_pg_bin_n,
                     Q_ph_pi0_n, Q_nu_mu_n, Q_nu_e_n, p_pg_loss, p_bh_loss,
                     max_rho_pg) = _compute_photohadronic(
                        np_bin, self.gp_grid, n_ph_tot, self.x_grid, self.dlnx,
                        self.g_grid, self.dlng,
                        self.rhos1, self.s1, self.d1, self.B1,
                        self.rhos2, self.t2, self.rhos3, self.t3,
                        c.include_bh, c.include_pg, bh_broad,
                    )
                    Q_e_bh_bin = Q_e_bh_bin_n
                    Q_e_pg_bin = Q_e_pg_bin_n
                    Q_ph_pi0 = Q_ph_pi0_n
                    Q_nu_mu = Q_nu_mu_n
                    Q_nu_e = Q_nu_e_n
                if c.include_psyn and S_p is not None:
                    Q_ph_psyn = S_p @ np_bin
                else:
                    Q_ph_psyn = np.zeros_like(self.x_grid)
                # Re-solve protons immediately with updated losses for crisp balance
                np_bin_chk = _solve_steady_cooling_upwind(
                    Q_p_pri_bin, self.gp_grid, gdot_p_syn + gdot_p_bh + gdot_p_pg + gdot_p_ad, t_esc_p
                )
                np_bin = (1.0 - c.damping) * np_bin + c.damping * np_bin_chk if it > 2 else np_bin_chk

            # 2. Solve total e+/e- population with all injections & current IC cooling
            Q_e_tot_bin = Q_e_pri_bin + Q_e_bh_bin + Q_e_pg_bin + Q_e_gg_bin
            ne_bin_new = _solve_steady_cooling_upwind(
                Q_e_tot_bin, self.g_grid, gdot_e_syn + gdot_e_ic + gdot_e_ad, t_esc_e
            )
            if it == 1:
                ne_bin = ne_bin_new
            else:
                ne_bin = (1.0 - c.damping) * ne_bin + c.damping * ne_bin_new

            # 3. Compute e+/e- synchrotron + SSA + full KN IC emission & cooling
            Q_ph_esyn = S_e @ ne_bin
            Q_ph_ic, gdot_e_ic_new, p_tgt_loss = _build_ic_3d_sparse_or_apply(
                n_ph_tot, self.g_grid, self.x_grid, self.dlnx, ne_bin
            )
            if c.include_ssa:
                n_e_dens = ne_bin / (self.g_grid * self.dlng)
                alpha_ssa = _apply_ssa_opacity(n_e_dens, self.g_grid, self.dlng, self.x_grid, S_e)
                tau_ssa = alpha_ssa * mp.C_LIGHT * t_esc_ph
                # Apply SSA attenuation specifically to total photon emissivity
            else:
                alpha_ssa = np.zeros_like(self.x_grid)
                tau_ssa = np.zeros_like(self.x_grid)

            # 4. Internal gamma-gamma absorption + pair cascade reinjection
            Q_ph_raw = Q_ph_esyn + Q_ph_ic + Q_ph_psyn + Q_ph_pi0
            # Combine SSA cleanly on soft photons: Q_after_ssa = Q_raw / (1 + tau_ssa)
            # (SSA only acts where tau_gg ~ 0 and vice versa; disjoint by 10+ decades in energy!)
            if c.include_ssa:
                Q_ph_after_ssa = Q_ph_raw / (1.0 + tau_ssa)
                p_ssa_abs = V_blob * mp.ME_C2_ERG * np.sum((Q_ph_raw - Q_ph_after_ssa) * dx_arr * self.x_grid)
            else:
                Q_ph_after_ssa = Q_ph_raw
                p_ssa_abs = 0.0

            (alpha_gg_int, alpha_gg_ext, tau_gg, n_ph_int_new, Q_ph_esc,
             Q_e_gg_bin_new, p_abs_int, p_abs_ext) = _apply_gg_absorption_and_pairs(
                n_ph_int, n_ph_ext, Q_ph_after_ssa, self.x_grid, self.g_grid,
                self.dlnx, self.dlng, self.K_gg, t_esc_ph, esc_sphere,
                c.include_gg_abs, c.include_cascades, self._dummy_aan, 0.0, 0,
            )

            # Convergence check on bolometrically relevant photon & electron energy densities
            e_old_ph = n_ph_int * (self.x_grid ** 2)
            e_new_ph = n_ph_int_new * (self.x_grid ** 2)
            e_old_el = ne_bin * self.g_grid
            e_new_el = ne_bin_new * self.g_grid
            mph = e_new_ph > (e_new_ph.max() * 1e-6 + 1e-99)
            mel = e_new_el > (e_new_el.max() * 1e-6 + 1e-99)
            d_ph = np.max(np.abs(e_new_ph[mph] - e_old_ph[mph]) / (e_new_ph[mph] + 1e-99)) if np.any(mph) else 0.0
            mph_s = mph & soft_mask
            d_ph_soft = np.max(np.abs(e_new_ph[mph_s] - e_old_ph[mph_s]) / (e_new_ph[mph_s] + 1e-99)) if np.any(mph_s) else 0.0
            d_el = np.max(np.abs(e_new_el[mel] - e_old_el[mel]) / (e_new_el[mel] + 1e-99)) if np.any(mel) else 0.0
            rel_diff = max(float(d_ph), float(d_el))
            prev_d_ph = float(d_ph)
            prev_d_ph_soft = float(d_ph_soft)
            # Adaptive damping safeguard for high-tau_gg nonlinear pair cascades
            if it > 3 and rel_diff > 1.05 * prev_rel_diff and eff_damp > 0.12:
                eff_damp = max(0.12, eff_damp * 0.7)
            prev_rel_diff = rel_diff

            if it == 1:
                n_ph_int = n_ph_int_new
                gdot_e_ic = gdot_e_ic_new
                Q_e_gg_bin = Q_e_gg_bin_new
            else:
                n_ph_int = (1.0 - eff_damp) * n_ph_int + eff_damp * n_ph_int_new
                gdot_e_ic = (1.0 - eff_damp) * gdot_e_ic + eff_damp * gdot_e_ic_new
                Q_e_gg_bin = (1.0 - eff_damp) * Q_e_gg_bin + eff_damp * Q_e_gg_bin_new

            if it >= 4 and rel_diff < c.tol and (params.L_p <= 0.0 or recompute_ph):
                break

        # Final clean consistent pass to evaluate exact ledger & component decomposition
        n_ph_tot = n_ph_int + n_ph_ext
        # Exact energy ledger (comoving [erg/s])
        L_e_inj = V_blob * mp.ME_C2_ERG * np.sum(Q_e_pri_bin * self.g_grid)
        L_p_inj = V_blob * mp.MP_C2_ERG * np.sum(Q_p_pri_bin * self.gp_grid)
        L_inj_tot = L_e_inj + L_p_inj

        L_gam_esc = V_blob * mp.ME_C2_ERG * np.sum(Q_ph_esc * dx_arr * self.x_grid)
        L_nu_mu = V_blob * mp.ME_C2_ERG * np.sum(Q_nu_mu * dx_arr * self.x_grid)
        L_nu_e = V_blob * mp.ME_C2_ERG * np.sum(Q_nu_e * dx_arr * self.x_grid)
        L_nu_esc = L_nu_mu + L_nu_e
        L_e_esc = V_blob * mp.ME_C2_ERG * np.sum((ne_bin / t_esc_e) * self.g_grid)
        L_p_esc = V_blob * mp.MP_C2_ERG * np.sum((np_bin / t_esc_p) * self.gp_grid)
        L_ad = V_blob * (
            mp.ME_C2_ERG * np.sum(gdot_e_ad * ne_bin)
            + mp.MP_C2_ERG * np.sum(gdot_p_ad * np_bin)
        )
        # External photon energy absorbed into IC boost & gamma-gamma pair creation
        L_ext_in = V_blob * (p_tgt_loss * (0.0) + p_abs_ext)
        # Separate exact internal vs external target photon energy taken by IC:
        frac_ext_u = (
            np.sum(n_ph_ext * self.x_grid * dx_arr) /
            max(np.sum(n_ph_tot * self.x_grid * dx_arr), 1e-99)
        )
        L_ic_tgt = V_blob * p_tgt_loss
        L_ext_abs_gg = V_blob * p_abs_ext

        # Exact internal conservation checks (electron, proton, photon, total):
        L_e_cool_syn = V_blob * mp.ME_C2_ERG * np.sum(gdot_e_syn * ne_bin)
        L_e_cool_ic = V_blob * mp.ME_C2_ERG * np.sum(gdot_e_ic * ne_bin)
        L_e_cool_ad = V_blob * mp.ME_C2_ERG * np.sum(gdot_e_ad * ne_bin)
        L_e_sec_bh = V_blob * mp.ME_C2_ERG * np.sum(Q_e_bh_bin * self.g_grid)
        L_e_sec_pg = V_blob * mp.ME_C2_ERG * np.sum(Q_e_pg_bin * self.g_grid)
        L_e_sec_gg = V_blob * mp.ME_C2_ERG * np.sum(Q_e_gg_bin * self.g_grid)
        L_e_in_tot = L_e_inj + L_e_sec_bh + L_e_sec_pg + L_e_sec_gg
        L_e_out_tot = L_e_esc + L_e_cool_syn + L_e_cool_ic + L_e_cool_ad
        e_res_el = (L_e_in_tot - L_e_out_tot) / max(L_e_in_tot, 1e-99)

        L_p_syn = V_blob * mp.ME_C2_ERG * np.sum(Q_ph_psyn * dx_arr * self.x_grid)
        L_p_cool_syn = V_blob * mp.MP_C2_ERG * np.sum(gdot_p_syn * np_bin)
        L_p_cool_bh = V_blob * p_bh_loss
        L_p_cool_pg = V_blob * p_pg_loss
        L_p_cool_ad = V_blob * mp.MP_C2_ERG * np.sum(gdot_p_ad * np_bin)
        L_p_out_tot = L_p_esc + L_p_cool_syn + L_p_cool_bh + L_p_cool_pg + L_p_cool_ad
        e_res_p = (L_p_inj - L_p_out_tot) / max(L_p_inj, 1e-99) if L_p_inj > 0 else 0.0

        L_ph_esyn = V_blob * mp.ME_C2_ERG * np.sum(Q_ph_esyn * dx_arr * self.x_grid)
        L_ph_ic = V_blob * mp.ME_C2_ERG * np.sum(Q_ph_ic * dx_arr * self.x_grid)
        L_ph_pi0 = V_blob * mp.ME_C2_ERG * np.sum(Q_ph_pi0 * dx_arr * self.x_grid)
        L_ph_gg_abs_int = V_blob * p_abs_int
        L_ph_raw = L_ph_esyn + L_ph_ic + L_ph_pi0 + L_p_syn
        L_ph_out = L_gam_esc + L_ph_gg_abs_int + p_ssa_abs
        e_res_ph = (L_ph_raw - L_ph_out) / max(L_ph_raw, 1e-99)

        # Global total energy conservation:
        # L_inj + L_ic_tgt + L_ext_abs_gg == L_gam_esc + L_nu_esc + L_p_esc + L_e_esc + L_ssa + L_ad
        L_glob_in = L_inj_tot + L_ic_tgt + L_ext_abs_gg
        L_glob_out = L_gam_esc + L_nu_esc + L_p_esc + L_e_esc + p_ssa_abs + L_ad
        e_res_glob = (L_glob_in - L_glob_out) / max(L_glob_in, 1e-99)

        # Component attribution (linear split of escaping gamma rays into primary-leptonic
        # vs hadronic-triggered — exact because photon transport equation is linear in Q
        # once equilibrium n_ph_tot, gdot_e_ic, tau_gg, tau_ssa are fixed!)
        comp = {}
        if record_components:
            trans = np.where(Q_ph_raw > 0.0, Q_ph_esc / np.maximum(Q_ph_raw, 1e-300), 0.0)
            # Split steady-state electrons linearly by injection origin
            denom_g = gdot_e_syn + gdot_e_ic + gdot_e_ad
            ne_pri = _solve_steady_cooling_upwind(Q_e_pri_bin, self.g_grid, denom_g, t_esc_e)
            ne_bh = _solve_steady_cooling_upwind(Q_e_bh_bin, self.g_grid, denom_g, t_esc_e)
            ne_pg = _solve_steady_cooling_upwind(Q_e_pg_bin, self.g_grid, denom_g, t_esc_e)
            ne_gg = _solve_steady_cooling_upwind(Q_e_gg_bin, self.g_grid, denom_g, t_esc_e)
            # Escaping radiation from each component (after SSA & gamma-gamma attenuation!)
            Q_esyn_pri = (S_e @ ne_pri) * trans
            Q_ic_pri, _, _ = _build_ic_3d_sparse_or_apply(n_ph_tot, self.g_grid, self.x_grid, self.dlnx, ne_pri)
            Q_ic_pri *= trans
            Q_esyn_bh = (S_e @ ne_bh) * trans
            Q_ic_bh, _, _ = _build_ic_3d_sparse_or_apply(n_ph_tot, self.g_grid, self.x_grid, self.dlnx, ne_bh)
            Q_ic_bh *= trans
            Q_esyn_pg = (S_e @ ne_pg) * trans
            Q_ic_pg, _, _ = _build_ic_3d_sparse_or_apply(n_ph_tot, self.g_grid, self.x_grid, self.dlnx, ne_pg)
            Q_ic_pg *= trans
            Q_esyn_gg = (S_e @ ne_gg) * trans
            Q_ic_gg, _, _ = _build_ic_3d_sparse_or_apply(n_ph_tot, self.g_grid, self.x_grid, self.dlnx, ne_gg)
            Q_ic_gg *= trans
            Q_psyn_esc = Q_ph_psyn * trans
            Q_pi0_esc = Q_ph_pi0 * trans
            # Track how much of gamma-gamma cascade pairs came from hadronic photons vs leptonic!
            # (In steady state, if primary leptons produce VHE photons that pair-produce,
            #  that cascade is leptonic; hadronic VHE photons that pair-produce trigger hadronic cascades.
            #  First-order exact split weighted by absorbed photon power in each origin:)
            abs_w = np.where(Q_ph_raw > 0.0, (Q_ph_after_ssa - Q_ph_esc) * dx_arr * self.x_grid, 0.0)
            p_abs_lep = np.sum(abs_w * (Q_esyn_pri + Q_ic_pri) / np.maximum(Q_ph_esc, 1e-300))
            p_abs_had = np.sum(abs_w * (Q_psyn_esc + Q_pi0_esc + Q_esyn_bh + Q_ic_bh + Q_esyn_pg + Q_ic_pg) / np.maximum(Q_ph_esc, 1e-300))
            f_gg_had = float(p_abs_had / max(p_abs_lep + p_abs_had, 1e-300))
            # Direct (pre-cascade) vs total hadronic attribution
            Q_lep_esc = Q_esyn_pri + Q_ic_pri + (1.0 - f_gg_had) * (Q_esyn_gg + Q_ic_gg)
            Q_had_esc = Q_psyn_esc + Q_pi0_esc + Q_esyn_bh + Q_ic_bh + Q_esyn_pg + Q_ic_pg + f_gg_had * (Q_esyn_gg + Q_ic_gg)
            comp = {
                "esyn_pri": Q_esyn_pri, "ic_pri": Q_ic_pri,
                "esyn_bh": Q_esyn_bh, "ic_bh": Q_ic_bh,
                "esyn_pg": Q_esyn_pg, "ic_pg": Q_ic_pg,
                "esyn_gg": Q_esyn_gg, "ic_gg": Q_ic_gg,
                "psyn": Q_psyn_esc, "pi0": Q_pi0_esc,
                "lep_tot": Q_lep_esc, "had_tot": Q_had_esc,
                "f_gg_had": f_gg_had,
            }

        # Observer-frame spectra: E_obs [eV], nuFnu [erg cm^-2 s^-1]
        d_L = mp.luminosity_distance_cm(params.z)
        E_obs_eV = self.x_grid * mp.ME_C2_EV * params.delta_D / (1.0 + params.z)
        obs_pref = (params.delta_D ** 4) / (4.0 * math.pi * d_L * d_L) if d_L > 0 else 1.0
        # eps' L'_eps' = V_blob * m_e c^2 * x^2 * Q_ph_esc
        nuFnu_tot = obs_pref * V_blob * mp.ME_C2_ERG * (self.x_grid ** 2) * Q_ph_esc
        nuFnu_nu_mu = obs_pref * V_blob * mp.ME_C2_ERG * (self.x_grid ** 2) * Q_nu_mu
        nuFnu_nu_e = obs_pref * V_blob * mp.ME_C2_ERG * (self.x_grid ** 2) * Q_nu_e
        nuFnu_nu_all = nuFnu_nu_mu + nuFnu_nu_e
        nuFnu_lep = obs_pref * V_blob * mp.ME_C2_ERG * (self.x_grid ** 2) * comp["lep_tot"] if comp else np.zeros_like(nuFnu_tot)
        nuFnu_had = obs_pref * V_blob * mp.ME_C2_ERG * (self.x_grid ** 2) * comp["had_tot"] if comp else np.zeros_like(nuFnu_tot)

        # Energy densities & two-sided jet power P_jet = 2 * pi R^2 Gamma^2 c (u_e + u_p + u_B)
        # (Standard factor 2 for two-sided jet; note single-jet = P_jet/2)
        u_e = mp.ME_C2_ERG * np.sum(ne_bin * self.g_grid)
        u_p = mp.MP_C2_ERG * np.sum(np_bin * self.gp_grid)
        u_ph = mp.ME_C2_ERG * np.sum(n_ph_int * self.x_grid * dx_arr)
        P_e_1 = math.pi * params.R_blob**2 * params.Gamma_b**2 * mp.C_LIGHT * u_e
        P_p_1 = math.pi * params.R_blob**2 * params.Gamma_b**2 * mp.C_LIGHT * u_p
        P_B_1 = math.pi * params.R_blob**2 * params.Gamma_b**2 * mp.C_LIGHT * u_B
        P_r_1 = math.pi * params.R_blob**2 * params.Gamma_b**2 * mp.C_LIGHT * u_ph
        P_jet_2s = 2.0 * (P_e_1 + P_p_1 + P_B_1)
        L_Edd = mp.L_EDD_PER_MSUN * params.M_BH

        # Band observer-frame fluxes & hadronic fractions
        lnE = np.log(E_obs_eV)
        def band_flux(arr, e1, e2):
            m = (E_obs_eV >= e1) & (E_obs_eV <= e2)
            return float(np.trapezoid(arr[m], lnE[m])) if np.sum(m) >= 2 else 0.0

        F_X = band_flux(nuFnu_tot, 2e3, 1e4)
        F_X_soft = band_flux(nuFnu_tot, 3e2, 1e4)
        F_MeV = band_flux(nuFnu_tot, 1e5, 1e8)
        F_GeV = band_flux(nuFnu_tot, 1e8, 1e11)
        F_TeV = band_flux(nuFnu_tot, 1e11, 1e13)
        F_gam_all = band_flux(nuFnu_tot, 1e8, 1e13)
        F_gam_had = band_flux(nuFnu_had, 1e8, 1e11)
        F_gam_lep = band_flux(nuFnu_lep, 1e8, 1e11)
        F_gam_all_had = band_flux(nuFnu_had, 1e8, 1e13)
        F_gam_all_lep = band_flux(nuFnu_lep, 1e8, 1e13)
        F_X_had = band_flux(nuFnu_had, 2e3, 1e4)
        F_X_lep = band_flux(nuFnu_lep, 2e3, 1e4)
        F_MeV_had = band_flux(nuFnu_had, 1e5, 1e8)
        F_MeV_lep = band_flux(nuFnu_lep, 1e5, 1e8)
        F_opt = band_flux(nuFnu_tot, 1.0, 10.0)
        F_bol = band_flux(nuFnu_tot, E_obs_eV[0], E_obs_eV[-1])
        F_nu_all = float(np.trapezoid(nuFnu_nu_all, lnE))
        F_nu_mu = float(np.trapezoid(nuFnu_nu_mu, lnE))
        E_nu_pk_PeV = float(E_obs_eV[np.argmax(nuFnu_nu_all)] * 1e-15) if F_nu_all > 0 else 0.0

        # Compactness parameter l_gamma = L'_gam * sigma_T / (4 pi R' m_e c^3)
        ell_gam = (L_gam_esc * mp.SIGMA_T) / (4.0 * math.pi * params.R_blob * mp.ME_C2_ERG * mp.C_LIGHT)
        ell_inj = (L_inj_tot * mp.SIGMA_T) / (4.0 * math.pi * params.R_blob * mp.ME_C2_ERG * mp.C_LIGHT)

        # Interpolate tau_gg at observer energies 1 GeV, 10 GeV, 100 GeV, 1 TeV
        tau_at = {}
        for lbl, e_ev in [("1GeV", 1e9), ("10GeV", 1e10), ("100GeV", 1e11), ("1TeV", 1e12), ("10TeV", 1e13)]:
            tau_at[lbl] = float(np.interp(math.log(e_ev), lnE, tau_gg))

        # Escaping CR spectrum (observer-frame isotropic-equivalent E^2 dN/dE equivalent)
        Q_cr_esc_bin = np_bin / t_esc_p
        E_cr_obs_eV = self.gp_grid * mp.MP_C2_EV * params.delta_D / (1.0 + params.z)
        nuFnu_cr_esc = obs_pref * V_blob * mp.MP_C2_ERG * (self.gp_grid * Q_cr_esc_bin / self.dlngp)
        # Escaping CR fraction above 1 PeV, 10 PeV, 1 EeV (comoving & observer)
        L_cr_gt_1PeV = V_blob * mp.MP_C2_ERG * np.sum(Q_cr_esc_bin[E_cr_obs_eV >= 1e15] * self.gp_grid[E_cr_obs_eV >= 1e15])

        # Comoving gamma-ray luminosity in 0.1-100 GeV (obs band mapped back)
        L_gam_GeV_com = F_GeV / obs_pref if obs_pref > 0 else 0.0
        L_gam_all_com = F_gam_all / obs_pref if obs_pref > 0 else 0.0

        return {
            "params": asdict(params),
            "cfg": asdict(c),
            "converged": bool(rel_diff < c.tol),
            "n_iter": int(n_iter),
            "rel_diff": float(rel_diff),
            "max_rho_pg": float(max_rho_pg),
            "ext_info": ext_info,
            # Grids & spectra
            "g_grid": self.g_grid, "gp_grid": self.gp_grid, "x_grid": self.x_grid,
            "E_obs_eV": E_obs_eV, "E_cr_obs_eV": E_cr_obs_eV,
            "ne_bin": ne_bin, "np_bin": np_bin,
            "n_ph_int": n_ph_int, "n_ph_ext": n_ph_ext,
            "tau_gg": tau_gg, "tau_ssa": tau_ssa,
            "nuFnu_tot": nuFnu_tot, "nuFnu_lep": nuFnu_lep, "nuFnu_had": nuFnu_had,
            "nuFnu_nu_all": nuFnu_nu_all, "nuFnu_nu_mu": nuFnu_nu_mu, "nuFnu_nu_e": nuFnu_nu_e,
            "nuFnu_cr_esc": nuFnu_cr_esc,
            "comp": comp,
            # Integrated fluxes & ratios
            "metrics": {
                "F_opt": F_opt, "F_X": F_X, "F_X_soft": F_X_soft, "F_MeV": F_MeV,
                "F_GeV": F_GeV, "F_TeV": F_TeV, "F_gam_all": F_gam_all, "F_bol": F_bol,
                "F_nu_all": F_nu_all, "F_nu_mu": F_nu_mu, "E_nu_pk_PeV": E_nu_pk_PeV,
                "f_had_GeV": F_gam_had / max(F_gam_had + F_gam_lep, 1e-99) if (F_gam_had + F_gam_lep) > 0 else 0.0,
                "f_had_gam_all": F_gam_all_had / max(F_gam_all_had + F_gam_all_lep, 1e-99) if (F_gam_all_had + F_gam_all_lep) > 0 else 0.0,
                "f_had_X": F_X_had / max(F_X_had + F_X_lep, 1e-99) if (F_X_had + F_X_lep) > 0 else 0.0,
                "f_had_MeV": F_MeV_had / max(F_MeV_had + F_MeV_lep, 1e-99) if (F_MeV_had + F_MeV_lep) > 0 else 0.0,
                "L_nu_over_L_GeV": F_nu_all / F_GeV if F_GeV > 0 else 0.0,
                "L_numu_over_L_GeV": F_nu_mu / F_GeV if F_GeV > 0 else 0.0,
                "L_nu_over_L_gam_all": F_nu_all / F_gam_all if F_gam_all > 0 else 0.0,
                "L_CR_over_L_GeV": L_p_esc / L_gam_GeV_com if L_gam_GeV_com > 0 else 0.0,
                "L_CR_over_L_gam_all": L_p_esc / L_gam_all_com if L_gam_all_com > 0 else 0.0,
                "L_CR_gt1PeV_over_L_GeV": L_cr_gt_1PeV / L_gam_GeV_com if L_gam_GeV_com > 0 else 0.0,
                "L_X_over_L_GeV": F_X / F_GeV if F_GeV > 0 else 0.0,
                "L_MeV_over_L_GeV": F_MeV / F_GeV if F_GeV > 0 else 0.0,
                "L_TeV_over_L_GeV": F_TeV / F_GeV if F_GeV > 0 else 0.0,
                "L_e_inj": L_e_inj, "L_p_inj": L_p_inj,
                "L_gam_esc": L_gam_esc, "L_nu_esc": L_nu_esc, "L_p_esc": L_p_esc, "L_e_esc": L_e_esc,
                "L_p_cool_bh": L_p_cool_bh, "L_p_cool_pg": L_p_cool_pg, "L_p_cool_syn": L_p_cool_syn,
                "L_ph_pi0": L_ph_pi0, "L_ph_gg_abs_int": L_ph_gg_abs_int,
                "L_ext_abs_gg": L_ext_abs_gg, "L_ic_tgt": L_ic_tgt,
                "L_ssa": p_ssa_abs, "L_ad": L_ad,
                "u_e": u_e, "u_p": u_p, "u_B": u_B, "u_ph": u_ph,
                "P_e_1": P_e_1, "P_p_1": P_p_1, "P_B_1": P_B_1, "P_r_1": P_r_1,
                "P_jet_2s": P_jet_2s, "L_Edd": L_Edd, "P_jet_over_LEdd": P_jet_2s / L_Edd,
                "baryonic_loading": L_p_inj / max(L_e_inj, 1e-99),
                "ell_gam": ell_gam, "ell_inj": ell_inj,
                "tau_gg_1GeV": tau_at["1GeV"], "tau_gg_10GeV": tau_at["10GeV"],
                "tau_gg_100GeV": tau_at["100GeV"], "tau_gg_1TeV": tau_at["1TeV"],
                "tau_gg_10TeV": tau_at["10TeV"],
                "f_gg_had": comp.get("f_gg_had", 0.0),
                # Conservation residuals
                "e_res_el": e_res_el,
                "e_res_p": e_res_p,
                "e_res_ph": e_res_ph,
                "e_res_glob": e_res_glob,
                "nu_eff_pg": L_nu_esc / max(L_p_inj, 1e-99) if L_p_inj > 0 else 0.0,
                "bh_eff": L_p_cool_bh / max(L_p_inj, 1e-99) if L_p_inj > 0 else 0.0,
                "pg_eff": L_p_cool_pg / max(L_p_inj, 1e-99) if L_p_inj > 0 else 0.0,
                "psyn_eff": L_p_cool_syn / max(L_p_inj, 1e-99) if L_p_inj > 0 else 0.0,
                "cr_esc_eff": L_p_esc / max(L_p_inj, 1e-99) if L_p_inj > 0 else 0.0,
            },
        }
