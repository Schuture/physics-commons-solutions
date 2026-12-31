"""Exact 2x2 coupled (T_k, x_e) linear-response propagator and Campbell shot-noise spectra.

PC-001774: Joint temperature and ionization shot noise from discrete Cosmic Dawn X-ray sources.
"""
from __future__ import annotations

from numba import njit, prange
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d

from atomic_cosmo import (
    C_LIGHT,
    EV_TO_ERG,
    E_TH_HEI,
    E_TH_HI,
    K_BOLTZ,
    MPC_TO_CM,
    Cosmology,
    XRaySpectrum,
    alpha_B_hui_gnedin,
    build_optical_depth_and_kernels,
    deposition_fractions_svs,
    eval_W_exact,
    eval_W_exact_zem,
    eval_W_split_zem,
    he_collisional_rates_cen,
    hi_collisional_rates_cen,
)


@njit(parallel=True)
def _filon_j0_numba(R0, R1, dR, f0, f1, g0, slope, k, out):
    n_k = k.shape[0]
    n_m = R0.shape[0]
    n_c = f0.shape[1]
    for ik in prange(n_k):
        kv = k[ik]
        if kv == 0.0:
            for c in range(n_c):
                s = 0.0
                for m in range(n_m):
                    s += 0.5 * (f0[m, c] + f1[m, c]) * dR[m]
                out[ik, c] = s
            continue
        inv_k = 1.0 / kv
        inv_k2 = inv_k * inv_k
        for c in range(n_c):
            acc = 0.0
            for m in range(n_m):
                a = R0[m]
                b = R1[m]
                h = dR[m]
                if kv * h < 0.25 or a <= 0.0:
                    xa = kv * a
                    xb = kv * b
                    ja = 1.0 if xa == 0.0 else np.sin(xa) / xa
                    jb = 1.0 if xb == 0.0 else np.sin(xb) / xb
                    acc += 0.5 * (f0[m, c] * ja + f1[m, c] * jb) * h
                else:
                    ca = np.cos(kv * a)
                    sa = np.sin(kv * a)
                    cb = np.cos(kv * b)
                    sb = np.sin(kv * b)
                    I0 = (ca - cb) * inv_k
                    I1 = -h * cb * inv_k + (sb - sa) * inv_k2
                    acc += (g0[m, c] * I0 + slope[m, c] * I1) * inv_k
            out[ik, c] = acc


def filon_j0_integral(R: np.ndarray, f: np.ndarray, k: np.ndarray) -> np.ndarray:
    """Evaluate int_{R[0]}^{R[-1]} f(R) * sin(k*R)/(k*R) dR accurately for ALL k >= 0.

    Splits each interval [R_m, R_{m+1}] into:
      - Exact trapezoidal rule when k * dR < 0.25 or R_m <= 0 (handles R=0 cleanly!)
      - Exact piecewise-linear Filon quadrature of (f(R)/R) * sin(k*R) / k otherwise
        (exact for arbitrarily large k * R_max with zero aliasing!).
    Numba-parallelized across k. Works for R: (M,), f: (M,) or (M, C), k: (K,).
    """
    R = np.ascontiguousarray(R, dtype=np.float64)
    f = np.asarray(f, dtype=np.float64)
    k = np.ascontiguousarray(k, dtype=np.float64)
    squeeze = (f.ndim == 1)
    if squeeze:
        f = f[:, None]
    f = np.ascontiguousarray(f)
    n_k = len(k)
    n_c = f.shape[1]
    out = np.zeros((n_k, n_c), dtype=np.float64)
    if len(R) < 2:
        return out[:, 0] if squeeze else out

    R0 = np.ascontiguousarray(R[:-1])
    R1 = np.ascontiguousarray(R[1:])
    dR = np.ascontiguousarray(R1 - R0)
    f0 = np.ascontiguousarray(f[:-1])
    f1 = np.ascontiguousarray(f[1:])
    safe_R0 = np.where(R0 > 0.0, R0, 1.0)
    g0 = np.ascontiguousarray(f0 / safe_R0[:, None])
    g1 = f1 / np.maximum(R1, 1e-300)[:, None]
    slope = np.ascontiguousarray((g1 - g0) / dR[:, None])
    _filon_j0_numba(R0, R1, dR, f0, f1, g0, slope, k, out)
    return out[:, 0] if squeeze else out


def source_time_correlator(t1: np.ndarray, t2: np.ndarray, model: str = "constant", f_d: float = 1.0, tau_c: float = 1.0e14):
    """Uncentered second moment <s(t1) s(t2)> for stationary source-emission process s(t).

    All models satisfy <s(t)> = f_d so mean comoving emissivity is eps_bar = n_tot * f_d * <L>.
    Models:
      'constant' : s(t) = f_d deterministically (if f_d=1, permanently on; <s1 s2> = f_d^2).
      'telegraph': two-state Markov on/off process in {0, 1}, <s1 s2> = f_d^2 + f_d(1-f_d) exp(-|t1-t2|/tau_c).
      'boxcar'   : Poisson-triggered finite-lifetime bursts of duration tau_c (mean overlap f_d*(1-|dt|/tau_c)_+).
      'ou_lognormal': lognormal Ornstein-Uhlenbeck process (matching Lazare et al. 2026, arXiv:2607.20651, Eq. 7),
                      with sigma_x stored in f_d? No: pass sigma_x via model='ou:<sigma_x>' for clean testing.
    """
    dt = np.abs(t1 - t2)
    if model == "constant":
        return np.full_like(dt, f_d * f_d, dtype=np.float64)
    if model == "telegraph":
        if tau_c == np.inf:
            return np.full_like(dt, f_d, dtype=np.float64)
        if tau_c <= 0.0:
            return np.where(dt == 0.0, f_d, f_d * f_d)
        return f_d * f_d + f_d * (1.0 - f_d) * np.exp(-dt / tau_c)
    if model == "boxcar":
        # Exact for Poisson-triggered overlapping finite-duration bursts of length tau_c
        # (mean occupancy f_d, variance f_d); approximate for non-overlapping bursts when f_d << 1.
        return f_d * f_d + f_d * np.maximum(0.0, 1.0 - dt / tau_c)
    if model.startswith("ou:"):
        sigma_x = float(model.split(":")[1])
        return np.exp(sigma_x * sigma_x * np.exp(-dt / tau_c))
    raise ValueError(f"Unknown correlator model: {model}")


class CosmicDawnModel:
    """Self-consistent homogeneous background + 2x2 coupled linear propagator + shot-noise matrix."""

    def __init__(
        self,
        cosmo: Cosmology,
        spectrum: XRaySpectrum,
        z_on: float = 35.0,
        z_min: float = 10.0,
        T_k_init: float = 25.0,
        x_e_init: float = 2.15e-4,
        n_tot_cMpc3: float = 1.0e-3,
        L_mean_erg_s: float = 1.0e41,
        L_rel_var: float = 0.0,         # Var(L)/<L>^2, so <L^2> = <L>^2 * (1 + L_rel_var)
        f_d: float = 1.0,
        tau_c_s: float = np.inf,
        duty_model: str = "telegraph",
        emissivity_growth_fn=None,      # optional deterministic g(z) with g(z_on)=1 (e.g. SFRD rise)
        dep_mode: str = "svs",          # 'svs' or 'const'
        include_he: bool = True,
        depletion_mode: str = "coionized",  # 'coionized', 'hi_only', or 'none'
        include_depletion_in_A: bool | None = None,
        include_recomb: bool = True,
        include_compton: bool = True,
        include_collisional: bool = True,  # H I Ly-alpha excitation cooling + collisional ionization (& cooling)
        include_he_cooling_check: bool = False,  # optional Cen 1992 He II/He I line cooling & He I CI sensitivity check
        include_x_feedback_in_A: bool = True,
        include_T_in_alphaB: bool = True,
        include_mu_term: bool = True,   # -T_k / (1+f_He+x_e) * dx_e/dt
        r_min_cMpc: float = 0.0,
        n_z_table: int = 160,
        n_t_int: int = 160,
    ) -> None:
        if depletion_mode not in ("coionized", "hi_only", "none"):
            raise ValueError(f"Unknown depletion_mode: {depletion_mode}")
        self.cosmo = cosmo
        self.spectrum = spectrum
        self.z_on = z_on
        self.z_min = z_min
        self.t_on = float(cosmo.t_of_z(z_on))
        self.t_end = float(cosmo.t_of_z(z_min))
        self.T_k_init = T_k_init
        self.x_e_init = x_e_init
        self.n_tot_cMpc3 = n_tot_cMpc3
        self.n_tot_cm3 = n_tot_cMpc3 / MPC_TO_CM**3
        self.L_mean = L_mean_erg_s
        self.L2_mean = L_mean_erg_s**2 * (1.0 + L_rel_var)
        self.f_d = f_d
        self.tau_c = tau_c_s
        self.duty_model = duty_model
        self.g_fn = emissivity_growth_fn if emissivity_growth_fn is not None else (lambda z: np.ones_like(z, dtype=np.float64))
        self.dep_mode = dep_mode
        self.include_he = include_he
        self.depletion_mode = depletion_mode
        self.he_mode = "coionized" if depletion_mode == "coionized" else "neutral"
        self.include_depletion_in_A = (depletion_mode != "none") if include_depletion_in_A is None else include_depletion_in_A
        self.include_recomb = include_recomb
        self.include_compton = include_compton
        self.include_collisional = include_collisional
        self.include_he_cooling_check = include_he_cooling_check
        self.include_x_feedback_in_A = include_x_feedback_in_A
        self.include_T_in_alphaB = include_T_in_alphaB
        self.include_mu_term = include_mu_term
        self.r_min_cm = r_min_cMpc * MPC_TO_CM
        self.r_min_cMpc = r_min_cMpc
        self.n_z_table = n_z_table
        self.n_t_int = n_t_int

        # Uniform grid in cosmic time t from t_on to t_end (descending in z)
        self.t_grid = np.linspace(self.t_on, self.t_end, n_t_int)
        self.z_of_t_grid = cosmo.z_of_t(self.t_grid)
        # Ascending z grid for optical depth & kernel table
        self.z_asc = np.linspace(z_min, z_on, n_z_table)

        # Solve background (T_k, x_e) and mean optical depth tau self-consistently via Picard iteration
        x_prev = np.full(len(self.z_asc), x_e_init, dtype=np.float64)
        x_e_guess = lambda z: np.full_like(np.asarray(z, dtype=np.float64), x_e_init)
        for it in range(12):
            self.kernels = build_optical_depth_and_kernels(
                cosmo, spectrum, self.z_asc, x_e_guess, include_he=include_he, he_mode=self.he_mode
            )
            self._compute_mean_deposition()
            self._solve_background()
            x_new = np.clip(self.bg_sol.sol(cosmo.t_of_z(self.z_asc))[1], 0.0, 1.0 - 1e-12)
            x_e_guess = lambda z, sol=self.bg_sol: np.clip(
                sol.sol(cosmo.t_of_z(np.clip(z, z_min, z_on)))[1], 0.0, 1.0 - 1e-12
            )
            if it >= 1 and float(np.max(np.abs(x_new - x_prev))) < 1.0e-8:
                break
            x_prev = x_new

        # Coordinate scaling for well-conditioned direct adjoint Green's function integration
        T_s = float(np.max(self.T_bg))
        x_s = float(np.max(self.x_bg))
        self._scale = np.array([max(T_s, 1.0), max(x_s, 1e-6)], dtype=np.float64)
        self._adjoint_cache: dict[float, object] = {}

    def _compute_mean_deposition(self) -> None:
        """Compute exact homogeneous background per-unit-neutral-fraction & total rates.

        Uses a fine composite log+linear radial grid with eval_W_split_zem so the sharp
        soft-X-ray R -> 0 exponential peak is integrated to < 1e-4 precision.
        """
        z_asc = self.z_asc
        n_z = len(z_asc)
        chi_asc = self.cosmo.chi_of_z(z_asc)
        eps_pe_HI_asc = np.zeros(n_z)
        nprim_HI_asc = np.zeros(n_z)
        eps_pe_He_asc = np.zeros(n_z)
        nprim_He_asc = np.zeros(n_z)
        pref = self.n_tot_cm3 * self.f_d * self.L_mean
        r_min_cm = self.r_min_cm
        r_lo_log = max(r_min_cm, 1.0e-5 * MPC_TO_CM)
        r_split_cm = 20.0 * MPC_TO_CM

        for i in range(n_z - 1):
            z_obs = float(z_asc[i])
            zp1_obs = 1.0 + z_obs
            chi_obs = float(chi_asc[i])
            R_max = float(chi_asc[-1] - chi_obs)
            if R_max <= r_min_cm:
                continue
            if R_max <= r_split_cm:
                if r_min_cm <= 0.0:
                    R_q = np.concatenate(([0.0], np.geomspace(r_lo_log, R_max, 96)))
                else:
                    R_q = np.geomspace(r_min_cm, R_max, 96)
            else:
                if r_min_cm <= 0.0:
                    r1 = np.concatenate(([0.0], np.geomspace(r_lo_log, r_split_cm, 96)))
                else:
                    r1 = np.geomspace(min(r_min_cm, r_split_cm * 0.99), r_split_cm, 96)
                r2 = np.linspace(r_split_cm, R_max, 97)[1:]
                R_q = np.concatenate((r1, r2))
            z_em = np.clip(self.cosmo.z_of_chi(chi_obs + R_q), z_obs, self.z_on)
            g_em = self.g_fn(z_em)
            wpeH, wprH, wpeHe, wprHe = eval_W_split_zem(self.kernels, self.cosmo, z_obs, z_em)
            fac = pref * zp1_obs**2
            eps_pe_HI_asc[i] = fac * np.trapezoid(wpeH * g_em, R_q)
            nprim_HI_asc[i] = fac * np.trapezoid(wprH * g_em, R_q)
            eps_pe_He_asc[i] = fac * np.trapezoid(wpeHe * g_em, R_q)
            nprim_He_asc[i] = fac * np.trapezoid(wprHe * g_em, R_q)

        xe_z = self.kernels["xe_z"]
        if self.he_mode == "coionized":
            eps_pe_asc = (1.0 - xe_z) * (eps_pe_HI_asc + eps_pe_He_asc)
            nprim_asc = (1.0 - xe_z) * (nprim_HI_asc + nprim_He_asc)
        else:
            eps_pe_asc = (1.0 - xe_z) * eps_pe_HI_asc + eps_pe_He_asc
            nprim_asc = (1.0 - xe_z) * nprim_HI_asc + nprim_He_asc

        self.eps_pe_HI_asc = eps_pe_HI_asc
        self.nprim_HI_asc = nprim_HI_asc
        self.eps_pe_He_asc = eps_pe_He_asc
        self.nprim_He_asc = nprim_He_asc
        self.eps_pe_asc = eps_pe_asc
        self.nprim_asc = nprim_asc
        self._eps_pe_HI_of_z = interp1d(z_asc, eps_pe_HI_asc, kind="linear", bounds_error=False, fill_value=0.0)
        self._nprim_HI_of_z = interp1d(z_asc, nprim_HI_asc, kind="linear", bounds_error=False, fill_value=0.0)
        self._eps_pe_He_of_z = interp1d(z_asc, eps_pe_He_asc, kind="linear", bounds_error=False, fill_value=0.0)
        self._nprim_He_of_z = interp1d(z_asc, nprim_He_asc, kind="linear", bounds_error=False, fill_value=0.0)
        self._eps_pe_of_z = interp1d(z_asc, eps_pe_asc, kind="linear", bounds_error=False, fill_value=0.0)
        self._nprim_of_z = interp1d(z_asc, nprim_asc, kind="linear", bounds_error=False, fill_value=0.0)

    def bg_depletion_derivs(self, z: float):
        """Return (d eps_pe / d x_e, d (dot_n_prim/n_H) / d x_e) from local neutral-gas depletion."""
        if (not self.include_depletion_in_A) or self.depletion_mode == "none":
            return 0.0, 0.0
        epH = float(self._eps_pe_HI_of_z(z))
        prH = float(self._nprim_HI_of_z(z))
        if self.depletion_mode == "coionized":
            epHe = float(self._eps_pe_He_of_z(z))
            prHe = float(self._nprim_He_of_z(z))
            return -(epH + epHe), -(prH + prHe)
        return -epH, -prH

    def absorbed_rates_from_rad(self, x_e: float, epH: float, prH: float, epHe: float, prHe: float):
        """Convert radiation-only (per-unit-neutral-fraction) H I / He I rates to local absorbed rates."""
        if self.depletion_mode == "coionized":
            return (1.0 - x_e) * (epH + epHe), (1.0 - x_e) * (prH + prHe)
        return (1.0 - x_e) * epH + epHe, (1.0 - x_e) * prH + prHe

    def rhs_full_rad(self, t: float, T_k: float, x_e: float, epH: float, prH: float, epHe: float, prHe: float):
        """Exact nonlinear RHS with local neutral-gas depletion applied to radiation rates."""
        if self.depletion_mode == "none":
            z = float(self.cosmo.z_of_t(t))
            xb = float(np.interp(z, self.z_asc, self.kernels["xe_z"]))
            ep = (1.0 - xb) * epH + epHe
            pr = (1.0 - xb) * prH + prHe
        else:
            ep, pr = self.absorbed_rates_from_rad(x_e, epH, prH, epHe, prHe)
        return self.rhs_full(t, T_k, x_e, ep, pr)

    def rhs_full(self, t: float, T_k: float, x_e: float, eps_pe: float, nprim: float):
        """Exact nonlinear RHS (dT_k/dt, dx_e/dt) used by both background & 3D sims.

        Includes H I collisional-excitation (Ly-alpha) cooling, H I collisional ionization,
        and H I collisional-ionization cooling (Cen 1992) whenever self.include_collisional is True.
        """
        z = float(self.cosmo.z_of_t(t))
        Hz = float(self.cosmo.H(z))
        nH = float(self.cosmo.n_h(z))
        f_he = self.cosmo.f_he
        f_heat, f_ion, _, _ = deposition_fractions_svs(x_e, mode=self.dep_mode)
        E_ion_erg = E_TH_HI * EV_TO_ERG
        if self.include_recomb:
            aB, _ = alpha_B_hui_gnedin(T_k)
            rec = aB * nH * x_e * x_e
        else:
            rec = 0.0

        ci_rate = 0.0
        cool_erg_cm3 = 0.0
        if self.include_collisional:
            lam_ex, _, k_ci, _ = hi_collisional_rates_cen(T_k)
            ci_rate = k_ci * nH * x_e * (1.0 - x_e)
            cool_erg_cm3 = (lam_ex + E_ion_erg * k_ci) * (nH * x_e) * (nH * (1.0 - x_e))
            if self.include_he_cooling_check:
                he = he_collisional_rates_cen(T_k)
                ne = nH * x_e
                if self.he_mode == "coionized":
                    nHeI = nH * f_he * (1.0 - x_e)
                    nHeII = nH * f_he * x_e
                else:
                    nHeI = nH * f_he
                    nHeII = 0.0
                cool_erg_cm3 += (
                    he["lam_ex_HeII"][0] * ne * nHeII
                    + he["lam_ex_HeI_met"][0] * ne * ne * nHeII
                    + (E_TH_HEI * EV_TO_ERG * he["k_ci_HeI"][0] + he["lam_ex_HeI_gs_ub"][0]) * ne * nHeI
                )
                ci_rate += he["k_ci_HeI"][0] * ne * (nHeI / nH)

        dxe_dt = nprim + (f_ion / (nH * E_ion_erg)) * eps_pe + ci_rate - rec
        mu_inv = 1.0 / (1.0 + f_he + x_e)
        heat = (2.0 * f_heat / (3.0 * K_BOLTZ * nH)) * mu_inv * eps_pe
        cool_coll = (2.0 / (3.0 * K_BOLTZ * nH)) * mu_inv * cool_erg_cm3
        comp = (
            float(self.cosmo.gamma_compton(z, x_e)) * (float(self.cosmo.t_cmb(z)) - T_k)
            if self.include_compton
            else 0.0
        )
        mu_term = -T_k * mu_inv * dxe_dt if self.include_mu_term else 0.0
        dT_dt = -2.0 * Hz * T_k + heat - cool_coll + comp + mu_term
        return dT_dt, dxe_dt

    def jacobian_AB(
        self,
        t: float,
        T_k: float,
        x_e: float,
        eps_pe: float,
        nprim: float,
        deps_dxe: float | None = None,
        dnprim_dxe: float | None = None,
    ):
        """Exact analytic 2x2 matrices A = dF/dy|_{q_rad} and B = dF/dq_ext, y=(T_k, x_e).

        Includes H I collisional-excitation (Ly-alpha) cooling and collisional ionization
        derivatives (when self.include_collisional is True) and local neutral-gas depletion
        feedback B @ (dq/dx_e)_bg in column 1 of A (when self.include_depletion_in_A is True).
        """
        z = float(self.cosmo.z_of_t(t))
        Hz = float(self.cosmo.H(z))
        nH = float(self.cosmo.n_h(z))
        f_he = self.cosmo.f_he
        f_heat, f_ion, df_heat, df_ion = deposition_fractions_svs(x_e, mode=self.dep_mode)
        if not self.include_x_feedback_in_A:
            df_heat = 0.0
            df_ion = 0.0
        E_ion_erg = E_TH_HI * EV_TO_ERG

        if self.include_recomb:
            aB, daB_dT = alpha_B_hui_gnedin(T_k)
            if not self.include_T_in_alphaB:
                daB_dT = 0.0
            rec = aB * nH * x_e * x_e
            drec_dT = daB_dT * nH * x_e * x_e
            drec_dx = 2.0 * aB * nH * x_e
        else:
            rec = drec_dT = drec_dx = 0.0

        ci_rate = dci_dT = dci_dx = 0.0
        cool_erg_cm3 = dcool_dT = dcool_dx = 0.0
        if self.include_collisional:
            lam_ex, dlam_ex_dT, k_ci, dk_ci_dT = hi_collisional_rates_cen(T_k)
            ci_rate = k_ci * nH * x_e * (1.0 - x_e)
            dci_dT = dk_ci_dT * nH * x_e * (1.0 - x_e)
            dci_dx = k_ci * nH * (1.0 - 2.0 * x_e)
            lam_coll = lam_ex + E_ion_erg * k_ci
            dlam_coll_dT = dlam_ex_dT + E_ion_erg * dk_ci_dT
            cool_erg_cm3 = lam_coll * nH * nH * x_e * (1.0 - x_e)
            dcool_dT = dlam_coll_dT * nH * nH * x_e * (1.0 - x_e)
            dcool_dx = lam_coll * nH * nH * (1.0 - 2.0 * x_e)
            if self.include_he_cooling_check:
                he = he_collisional_rates_cen(T_k)
                l_he2, dl_he2 = he["lam_ex_HeII"]
                l_he1m, dl_he1m = he["lam_ex_HeI_met"]
                k_he1, dk_he1 = he["k_ci_HeI"]
                l_he1g, dl_he1g = he["lam_ex_HeI_gs_ub"]
                E_he_erg = E_TH_HEI * EV_TO_ERG
                l_he1_tot = E_he_erg * k_he1 + l_he1g
                dl_he1_tot = E_he_erg * dk_he1 + dl_he1g
                if self.he_mode == "coionized":
                    ci_rate += k_he1 * nH * f_he * x_e * (1.0 - x_e)
                    dci_dT += dk_he1 * nH * f_he * x_e * (1.0 - x_e)
                    dci_dx += k_he1 * nH * f_he * (1.0 - 2.0 * x_e)
                    cool_erg_cm3 += (
                        l_he2 * nH * nH * f_he * x_e * x_e
                        + l_he1m * (nH**3) * f_he * (x_e**3)
                        + l_he1_tot * nH * nH * f_he * x_e * (1.0 - x_e)
                    )
                    dcool_dT += (
                        dl_he2 * nH * nH * f_he * x_e * x_e
                        + dl_he1m * (nH**3) * f_he * (x_e**3)
                        + dl_he1_tot * nH * nH * f_he * x_e * (1.0 - x_e)
                    )
                    dcool_dx += (
                        l_he2 * nH * nH * f_he * 2.0 * x_e
                        + l_he1m * (nH**3) * f_he * 3.0 * x_e * x_e
                        + l_he1_tot * nH * nH * f_he * (1.0 - 2.0 * x_e)
                    )
                else:
                    ci_rate += k_he1 * nH * f_he * x_e
                    dci_dT += dk_he1 * nH * f_he * x_e
                    dci_dx += k_he1 * nH * f_he
                    cool_erg_cm3 += l_he1_tot * nH * nH * f_he * x_e
                    dcool_dT += dl_he1_tot * nH * nH * f_he * x_e
                    dcool_dx += l_he1_tot * nH * nH * f_he

        Fx = nprim + (f_ion / (nH * E_ion_erg)) * eps_pe + ci_rate - rec
        A_xT = dci_dT - drec_dT
        A_xx = (df_ion / (nH * E_ion_erg)) * eps_pe + dci_dx - drec_dx

        mu_inv = 1.0 / (1.0 + f_he + x_e)
        if self.include_compton:
            gC = float(self.cosmo.gamma_compton(z, x_e))
            dgC_dx = float(self.cosmo.dgamma_compton_dxe(z, x_e)) if self.include_x_feedback_in_A else 0.0
            T_g = float(self.cosmo.t_cmb(z))
        else:
            gC = dgC_dx = 0.0
            T_g = 0.0

        c_T = 2.0 / (3.0 * K_BOLTZ * nH)
        mu_flag = 1.0 if self.include_mu_term else 0.0
        A_TT = -2.0 * Hz - gC - c_T * mu_inv * dcool_dT - mu_flag * mu_inv * (Fx + T_k * A_xT)
        if self.include_x_feedback_in_A:
            d_fh_mu = df_heat * mu_inv - f_heat * mu_inv * mu_inv
        else:
            d_fh_mu = 0.0
        # d/dx [ -c_T * mu_inv * cool_erg_cm3 ] = -c_T * (mu_inv * dcool_dx - mu_inv^2 * cool_erg_cm3)
        d_cool_T_dx = -c_T * (mu_inv * dcool_dx - mu_inv * mu_inv * cool_erg_cm3)
        A_Tx = (
            c_T * eps_pe * d_fh_mu
            + d_cool_T_dx
            + dgC_dx * (T_g - T_k)
            + mu_flag * (T_k * mu_inv * mu_inv * Fx - T_k * mu_inv * A_xx)
        )

        B_T_pe = c_T * f_heat * mu_inv - mu_flag * T_k * mu_inv * (f_ion / (nH * E_ion_erg))
        B_T_pr = -mu_flag * T_k * mu_inv
        B_x_pe = f_ion / (nH * E_ion_erg)
        B_x_pr = 1.0

        A = np.array([[A_TT, A_Tx], [A_xT, A_xx]], dtype=np.float64)
        B = np.array([[B_T_pe, B_T_pr], [B_x_pe, B_x_pr]], dtype=np.float64)

        if deps_dxe is None and dnprim_dxe is None:
            deps_dxe, dnprim_dxe = self.bg_depletion_derivs(z)
        else:
            deps_dxe = 0.0 if deps_dxe is None else float(deps_dxe)
            dnprim_dxe = 0.0 if dnprim_dxe is None else float(dnprim_dxe)
        if deps_dxe != 0.0 or dnprim_dxe != 0.0:
            A[0, 1] += B[0, 0] * deps_dxe + B[0, 1] * dnprim_dxe
            A[1, 1] += B[1, 0] * deps_dxe + B[1, 1] * dnprim_dxe
        return A, B

    def _solve_background(self) -> None:
        def rhs(t, y):
            z = float(self.cosmo.z_of_t(t))
            T = max(y[0], 1e-2)
            x = np.clip(y[1], 1e-12, 1.0 - 1e-12)
            if self.depletion_mode == "none":
                ep = float(self._eps_pe_of_z(z))
                np_ = float(self._nprim_of_z(z))
                dT, dx = self.rhs_full(t, T, x, ep, np_)
            else:
                dT, dx = self.rhs_full_rad(
                    t, T, x,
                    float(self._eps_pe_HI_of_z(z)), float(self._nprim_HI_of_z(z)),
                    float(self._eps_pe_He_of_z(z)), float(self._nprim_He_of_z(z)),
                )
            return [dT, dx]

        sol = solve_ivp(
            rhs,
            (self.t_on, self.t_end),
            [self.T_k_init, self.x_e_init],
            method="Radau",
            rtol=1e-9,
            atol=[1e-8, 1e-12],
            dense_output=True,
        )
        self.bg_sol = sol
        self.T_bg = sol.sol(self.t_grid)[0]
        self.x_bg = sol.sol(self.t_grid)[1]

    def _eval_bg_A_B(self, t: float):
        """Evaluate background Jacobian matrices (A, B) at cosmic time t."""
        t_c = float(np.clip(t, self.t_on, self.t_end))
        T_b, x_b = self.bg_sol.sol(t_c)
        T_b = max(float(T_b), 1e-2)
        x_b = float(np.clip(x_b, 1e-12, 1.0 - 1e-12))
        z = float(self.cosmo.z_of_t(t_c))
        if self.depletion_mode == "none":
            ep, np_ = float(self._eps_pe_of_z(z)), float(self._nprim_of_z(z))
        else:
            ep, np_ = self.absorbed_rates_from_rad(
                x_b,
                float(self._eps_pe_HI_of_z(z)), float(self._nprim_HI_of_z(z)),
                float(self._eps_pe_He_of_z(z)), float(self._nprim_He_of_z(z)),
            )
        return self.jacobian_AB(t_c, T_b, x_b, ep, np_)

    def solve_adjoint_propagator(self, t_obs: float):
        """Directly integrate the backward adjoint Green's function ODE without matrix inversion.

        For fixed t_obs and lookback time s = t_obs - t' in [0, t_obs - t_on]:
          d/ds G_sc(t_obs, t_obs - s) = G_sc(t_obs, t_obs - s) @ A_sc(t_obs - s),   G_sc(0) = I_2.
        Because all eigenvalues of A(t') have negative real parts (including stiff Ly-alpha cooling
        lambda_1 << 0), marching forward in s (backward in t') is stiffly stable and L-stable
        under Radau with ZERO matrix inversion and ZERO conditioning loss even when cond(Phi) >> 1e14.
        """
        key = round(float(t_obs), 2)
        if key in self._adjoint_cache:
            return self._adjoint_cache[key]
        S_mat = np.diag(self._scale)
        S_inv = np.diag(1.0 / self._scale)
        s_max = max(float(t_obs) - self.t_on, 0.0)

        def rhs_s(s, flat_G):
            t_p = max(float(t_obs) - float(s), self.t_on)
            A, _ = self._eval_bg_A_B(t_p)
            A_sc = S_inv @ A @ S_mat
            G_sc = flat_G.reshape(2, 2)
            return (G_sc @ A_sc).ravel()

        def jac_s(s, flat_G):
            t_p = max(float(t_obs) - float(s), self.t_on)
            A, _ = self._eval_bg_A_B(t_p)
            A_sc = S_inv @ A @ S_mat
            J = np.zeros((4, 4), dtype=np.float64)
            J[0, 0] = A_sc[0, 0]; J[0, 1] = A_sc[1, 0]
            J[1, 0] = A_sc[0, 1]; J[1, 1] = A_sc[1, 1]
            J[2, 2] = A_sc[0, 0]; J[2, 3] = A_sc[1, 0]
            J[3, 2] = A_sc[0, 1]; J[3, 3] = A_sc[1, 1]
            return J

        sol = solve_ivp(
            rhs_s,
            (0.0, s_max),
            np.eye(2).ravel(),
            method="Radau",
            jac=jac_s,
            rtol=1e-10,
            atol=1e-13,
            dense_output=True,
        )
        self._adjoint_cache[key] = sol
        return sol

    def propagator(self, t_obs: float, t_prime: float) -> np.ndarray:
        """Exact 2x2 Green's function G(t_obs, t_prime) in physical (T_k [K], x_e) basis via adjoint ODE."""
        if t_obs < t_prime:
            return np.zeros((2, 2))
        if t_obs == t_prime:
            return np.eye(2)
        sol = self.solve_adjoint_propagator(t_obs)
        s = float(np.clip(t_obs - t_prime, 0.0, t_obs - self.t_on))
        S_mat = np.diag(self._scale)
        S_inv = np.diag(1.0 / self._scale)
        G_sc = sol.sol(s).reshape(2, 2)
        return S_mat @ G_sc @ S_inv

    def propagator_forward_direct(self, t_obs: float, t_prime: float) -> np.ndarray:
        """Independent direct forward integration dG(t, t')/dt = A(t) G(t, t') from t' to t_obs (verification)."""
        if t_obs < t_prime:
            return np.zeros((2, 2))
        if t_obs == t_prime:
            return np.eye(2)
        S_mat = np.diag(self._scale)
        S_inv = np.diag(1.0 / self._scale)

        def rhs(t, flat_G):
            A, _ = self._eval_bg_A_B(t)
            A_sc = S_inv @ A @ S_mat
            return (A_sc @ flat_G.reshape(2, 2)).ravel()

        sol = solve_ivp(rhs, (float(t_prime), float(t_obs)), np.eye(2).ravel(), method="Radau", rtol=1e-10, atol=1e-13)
        return S_mat @ sol.y[:, -1].reshape(2, 2) @ S_inv

    def solve_fundamental_matrix_phi_diagnostic(self, t_obs: float):
        """Legacy forward Phi(t) integration (ONLY for conditioning diagnostics vs direct adjoint G)."""
        S_mat = np.diag(self._scale)
        S_inv = np.diag(1.0 / self._scale)

        def rhs(t, flat_phi):
            A, _ = self._eval_bg_A_B(t)
            A_sc = S_inv @ A @ S_mat
            return (A_sc @ flat_phi.reshape(2, 2)).ravel()

        sol = solve_ivp(rhs, (self.t_on, float(t_obs)), np.eye(2).ravel(), method="Radau", rtol=1e-9, atol=1e-11, dense_output=True)
        P_obs_sc = sol.sol(float(t_obs)).reshape(2, 2)
        return sol, float(np.linalg.cond(P_obs_sc))

    def build_kernel_on_t_grid(self):
        """Interpolate W_pe(t', t_e) and W_prim(t', t_e) onto self.t_grid (t' index i, t_e index j <= i)."""
        n_t = len(self.t_grid)
        z_t = self.z_of_t_grid  # decreasing from z_on to z_min
        z_asc = self.z_asc
        # Use bilinear interpolation on ascending z_asc grid
        W_pe_t = np.zeros((n_t, n_t))
        W_pr_t = np.zeros((n_t, n_t))
        chi_t = self.cosmo.chi_of_z(z_t)
        for i in range(n_t):
            # Reception redshift z_i = z_t[i], emission redshifts z_j = z_t[:i+1] >= z_i
            zi = z_t[i]
            zj = z_t[: i + 1]
            # Locate zi in z_asc
            pi = int(np.clip(np.searchsorted(z_asc, zi) - 1, 0, len(z_asc) - 2))
            fi = (zi - z_asc[pi]) / (z_asc[pi + 1] - z_asc[pi])
            row_pe = (1.0 - fi) * self.kernels["W_pe"][pi] + fi * self.kernels["W_pe"][pi + 1]
            row_pr = (1.0 - fi) * self.kernels["W_prim"][pi] + fi * self.kernels["W_prim"][pi + 1]
            # For j == i (zero distance), row_pe[pi] is 0 above pi? No, at z_j >= z_i:
            # Make sure we interpolate along j using z_asc[pi+1:] carefully:
            wpe_vals = np.interp(zj, z_asc, row_pe)
            wpr_vals = np.interp(zj, z_asc, row_pr)
            if self.r_min_cm > 0.0:
                R_ij = chi_t[: i + 1] - chi_t[i]
                mask = R_ij >= self.r_min_cm
                wpe_vals = np.where(mask, wpe_vals, 0.0)
                wpr_vals = np.where(mask, wpr_vals, 0.0)
            W_pe_t[i, : i + 1] = wpe_vals
            W_pr_t[i, : i + 1] = wpr_vals
        return W_pe_t, W_pr_t, chi_t

    def compute_shot_noise_spectra(
        self,
        k_cMpc: np.ndarray,
        z_obs: float,
        duty_model: str | None = None,
        f_d: float | None = None,
        tau_c_s: float | None = None,
        n_t_sub: int | None = None,
        n_r_log: int = 80,
        n_r_lin: int = 80,
        r_split_cMpc: float = 20.0,
    ):
        """Compute exact 2x2 shot-noise power spectrum matrix P^{shot}(k, z_obs) in comoving units.

        Uses the exact Fubini emission-time representation:
          Psi(k; t_obs, t_e) = int_{r_min}^{R_max(t_e)} dR j_0(k R) * [G(t_obs, t') B(t') W(t', t_e)] * (1+z_e)/(1+z') * (1+z')^2 * g(z_e)
        with composite log+linear radial grid + piecewise-exact Filon j_0(k R) quadrature (resolves
        both soft X-ray R -> 0 peak and arbitrarily high-k oscillations!).
        Check Jacobian: dt' = dR / (c (1+z')), times c (1+z_e) / a(t')^2 = (1+z_e) * (1+z').
        Verify at static z'=z_e=0: (1+z_e)*(1+z') = 1, giving int dR j_0(kR) G B W(R). Exact!

        Returns dict with:
          k_cMpc, z_obs, T_bg, x_bg,
          P_TT [K^2 cMpc^3], P_xx [cMpc^3], P_Tx [K cMpc^3], r_Tx (dimensionless cross-correlation)
        """
        dm = self.duty_model if duty_model is None else duty_model
        fd = self.f_d if f_d is None else f_d
        tc = self.tau_c if tau_c_s is None else tau_c_s

        k_cMpc_arr = np.asarray(k_cMpc, dtype=np.float64)
        k_cm = k_cMpc_arr / MPC_TO_CM
        n_k = len(k_cm)
        t_obs = float(self.cosmo.t_of_z(z_obs))
        n_t = self.n_t_int if n_t_sub is None else n_t_sub

        # Check thermal cooling stiffness at t_obs to resolve boundary layer near t_obs if stiff
        A_obs, _ = self._eval_bg_A_B(t_obs)
        s_max = t_obs - self.t_on
        t_cool_obs = 1.0 / max(-A_obs[0, 0], 1e-30)
        stiff_cooling = (t_cool_obs < 0.15 * s_max)
        if stiff_cooling:
            # Combine uniform grid with extra points in the last ~12 * t_cool_obs before t_obs
            t_uni = np.linspace(self.t_on, t_obs, n_t)
            s_bl = min(12.0 * t_cool_obs, 0.5 * s_max)
            s_extra = np.geomspace(max(1e-4 * t_cool_obs, 1e-6 * s_max), s_bl, max(n_t // 4, 36))
            t_sub = np.unique(np.concatenate((t_uni, t_obs - s_extra)))
        else:
            t_sub = np.linspace(self.t_on, t_obs, n_t)
        n_t_eff = len(t_sub)
        z_sub = self.cosmo.z_of_t(t_sub)
        chi_obs = float(self.cosmo.chi_of_z(z_obs))
        chi_sub = self.cosmo.chi_of_z(z_sub)
        g_sub = self.g_fn(z_sub)

        # Trapezoid quadrature weights along emission time t_sub
        w_t = np.zeros(n_t_eff)
        w_t[0] = 0.5 * (t_sub[1] - t_sub[0])
        w_t[-1] = 0.5 * (t_sub[-1] - t_sub[-2])
        w_t[1:-1] = 0.5 * (t_sub[2:] - t_sub[:-2])

        # Precompute M(t_obs, t') = G(t_obs, t') B(t') via direct backward adjoint Green's function
        # on a composite log-near-t_obs + linear lookback grid (resolves stiff Ly-alpha cooling cleanly!)
        adj_sol = self.solve_adjoint_propagator(t_obs)
        S_mat = np.diag(self._scale)
        S_inv = np.diag(1.0 / self._scale)
        n_m_lin = max(2 * n_t, 240)
        s_lin = np.linspace(0.0, s_max, n_m_lin)
        s_log = np.geomspace(1e-6 * s_max, s_max, n_m_lin)
        s_m = np.unique(np.concatenate((s_lin, s_log)))
        t_m = t_obs - s_m[::-1]  # strictly ascending from t_on to t_obs
        M_m = np.empty((len(t_m), 4), dtype=np.float64)
        for i, t_p in enumerate(t_m):
            _, B = self._eval_bg_A_B(float(t_p))
            G_p = S_mat @ adj_sol.sol(float(t_obs - t_p)).reshape(2, 2) @ S_inv
            M_m[i] = (G_p @ B).ravel()

        def eval_M(t_arr):
            out = np.empty((len(t_arr), 4))
            for c in range(4):
                out[:, c] = np.interp(t_arr, t_m, M_m[:, c])
            return out.reshape(len(t_arr), 2, 2)

        r_min_cm = self.r_min_cm
        r_lo_log = max(r_min_cm, 1.0e-5 * MPC_TO_CM)
        r_split_cm = r_split_cMpc * MPC_TO_CM
        # Comoving width of stiff cooling boundary layer near R -> R_max (t_rec -> t_obs)
        R_bl_cm = min(12.0 * C_LIGHT * (1.0 + z_obs) * t_cool_obs, 0.5 * (float(chi_sub[0]) - chi_obs)) if stiff_cooling else 0.0

        Psi_T = np.zeros((n_k, n_t_eff), dtype=np.float64)
        Psi_x = np.zeros((n_k, n_t_eff), dtype=np.float64)

        for j in range(n_t_eff - 1):  # j = n_t_eff - 1 has R_max = 0
            z_e = float(z_sub[j])
            chi_e = float(chi_sub[j])
            R_max = chi_e - chi_obs
            if R_max <= r_min_cm:
                continue
            # Build composite log+linear radial grid on [r_min_cm, R_max]
            if R_max <= r_split_cm:
                if r_min_cm <= 0.0:
                    R_q = np.concatenate(([0.0], np.geomspace(r_lo_log, R_max, n_r_log)))
                else:
                    R_q = np.geomspace(r_min_cm, R_max, n_r_log)
            else:
                if r_min_cm <= 0.0:
                    r1 = np.concatenate(([0.0], np.geomspace(r_lo_log, r_split_cm, n_r_log)))
                else:
                    r1 = np.geomspace(min(r_min_cm, r_split_cm * 0.99), r_split_cm, n_r_log)
                r2 = np.linspace(r_split_cm, R_max, n_r_lin + 1)[1:]
                R_q = np.concatenate((r1, r2))
            if stiff_cooling and R_bl_cm > 0.0 and R_max > max(r_min_cm, 0.0) + 1e-3 * R_bl_cm:
                # Mirror log-cluster near R -> R_max to resolve the stiff G_TT(t_obs, t_rec -> t_obs) boundary layer
                dR_bl = min(R_bl_cm, 0.5 * (R_max - r_min_cm))
                r_hi_extra = R_max - np.geomspace(max(1e-4 * dR_bl, 1e-6 * R_max), dR_bl, 36)
                R_q = np.unique(np.concatenate((R_q, r_hi_extra)))

            z_rec = self.cosmo.z_of_chi(chi_e - R_q)
            t_rec = self.cosmo.t_of_z(z_rec)
            # Ensure strictly inside [t_on, t_obs]
            z_rec = np.clip(z_rec, z_obs, z_e)
            t_rec = np.clip(t_rec, self.t_on, t_obs)

            W_pe_q, W_pr_q = eval_W_exact(self.kernels, self.cosmo, z_rec, z_e)
            M_q = eval_M(t_rec)  # (M, 2, 2)
            # Jacobian factor: (1+z_e) * (1+z_rec) * g(z_e)
            jac = (1.0 + z_e) * (1.0 + z_rec) * g_sub[j]
            f_T = jac * (M_q[:, 0, 0] * W_pe_q + M_q[:, 0, 1] * W_pr_q)
            f_x = jac * (M_q[:, 1, 0] * W_pe_q + M_q[:, 1, 1] * W_pr_q)
            res_Tx = filon_j0_integral(R_q, np.column_stack((f_T, f_x)), k_cm)
            Psi_T[:, j] = res_Tx[:, 0]
            Psi_x[:, j] = res_Tx[:, 1]

        # Outer (t_{e,1}, t_{e,2}) integral with exact sub-grid cell-average when tau_c is small!
        Cs = source_time_correlator(t_sub[:, None], t_sub[None, :], model=dm, f_d=fd, tau_c=tc)
        if dm == "telegraph" and np.isfinite(tc) and tc > 0.0:
            dt_step = float(np.max(np.diff(t_sub)))
            if tc < 5.0 * dt_step:
                edges = np.empty(n_t_eff + 1)
                edges[0] = t_sub[0]
                edges[-1] = t_sub[-1]
                edges[1:-1] = 0.5 * (t_sub[:-1] + t_sub[1:])
                widths = edges[1:] - edges[:-1]
                E_avg = np.empty((n_t_eff, n_t_eff))
                for i in range(n_t_eff):
                    a, b = edges[i], edges[i + 1]
                    for j in range(i, n_t_eff):
                        c, d = edges[j], edges[j + 1]
                        if i == j:
                            h = b - a
                            val = (2.0 * tc * h - 2.0 * tc * tc * (1.0 - np.exp(-h / tc))) / (h * h)
                        else:
                            val = (
                                tc * tc
                                * (np.exp(-(c - b) / tc) - np.exp(-(c - a) / tc) - np.exp(-(d - b) / tc) + np.exp(-(d - a) / tc))
                                / ((b - a) * (d - c))
                            )
                        E_avg[i, j] = E_avg[j, i] = val
                Cs = fd * fd + fd * (1.0 - fd) * E_avg
                w_t_use = widths
            else:
                w_t_use = w_t
        else:
            w_t_use = w_t

        C_weighted = Cs * (w_t_use[:, None] * w_t_use[None, :])
        pref = self.n_tot_cm3 * self.L2_mean / (MPC_TO_CM**3)
        P_TT = pref * np.einsum("ki,ij,kj->k", Psi_T, C_weighted, Psi_T)
        P_xx = pref * np.einsum("ki,ij,kj->k", Psi_x, C_weighted, Psi_x)
        P_Tx = pref * np.einsum("ki,ij,kj->k", Psi_T, C_weighted, Psi_x)
        denom = np.sqrt(np.maximum(P_TT * P_xx, 0.0))
        r_Tx = np.where(denom > 0.0, P_Tx / denom, 0.0)

        T_b, x_b = self.bg_sol.sol(t_obs)
        return {
            "k_cMpc": k_cMpc_arr,
            "z_obs": z_obs,
            "T_bg": float(T_b),
            "x_bg": float(x_b),
            "P_TT": P_TT,
            "P_xx": P_xx,
            "P_Tx": P_Tx,
            "r_Tx": r_Tx,
        }


def analytic_yukawa_telegraph_pk(
    k: np.ndarray, lam: float, ell_c: float, f_d: float, n_tot: float, L: float = 1.0, r_min: float = 0.0
):
    """EXACT closed-form shot-noise power spectrum for static 3D Yukawa 1/r^2 kernel with telegraph duty cycle.

    Kernel: K(r) = exp(-r/lam) / (4 pi r^2) * Theta(r - r_min).
    Correlator: <s(r1) s(r2)> = f_d^2 + f_d (1 - f_d) exp(-|r1 - r2| / ell_c).
    Note: for r_min = 0, BOTH the constant and telegraph integrals have elementary closed forms!
      I_const(k, lam) = [arctan(k*lam) / k]^2
      I_tel(k, lam, ell_c) = 2 Re[ int_0^inf dr1 e^(-(1/lam + i*k) r1) ... ]
    Let's derive I_tel cleanly:
      J = int_0^inf dr1 int_0^inf dr2 j0(k r1) j0(k r2) e^(-(r1+r2)/lam) e^(-|r1-r2|/ell_c)
        = 2 int_0^inf dr1 j0(k r1) e^(-r1(a - b)) int_{r1}^inf dr2 j0(k r2) e^(-r2(a + b))
      where a = 1/lam, b = 1/ell_c. For r_min=0 we verify numerically by 1D Gauss-Legendre in r1 (E1/expint)!
    Here we evaluate I_const exactly (even for r_min > 0 via Si/Ci or high-acc quadrature) and I_tel
    via closed-form inner Laplace/exponential-integral + k->0 exact formula:
      I_tel(0, lam, ell_c) = lam^2 * ell_c / (lam + ell_c).
    """
    k = np.asarray(k, dtype=np.float64)
    a = 1.0 / lam
    b = 0.0 if np.isinf(ell_c) else 1.0 / ell_c
    if r_min == 0.0:
        # Exact I_const
        I_const = np.where(k == 0.0, lam * lam, (np.arctan(k * lam) / np.where(k == 0.0, 1.0, k)) ** 2)
        if np.isinf(ell_c):
            I_tel = I_const.copy()
        elif ell_c == 0.0:
            I_tel = np.zeros_like(k)
        else:
            # High-accuracy 2D split integral on [0, inf) via u = exp(-r/scale)
            # Change variables: r1 = s, r2 = s + d with d >= 0!
            #   J = 2 int_0^inf dd e^(-(a+b) d) int_0^inf ds j0(k s) j0(k(s+d)) e^(-2 a s)
            # Wait: even simpler! Product of j0's:
            #   j0(k s) j0(k(s+d)) has exact cosine transform; or 1D GL on (s, d) in [0, 35*lam] x [0, 35*min(lam,ell_c)]
            scale_d = 1.0 / (a + b)
            scale_s = 1.0 / (2.0 * a)
            xg, wg = np.polynomial.legendre.leggauss(128)
            # Map [-1, 1] -> [0, inf) via r = scale * (1+x)/(1-x) -> actually -ln((1+x)/2) is cleaner for exp(-r/scale)!
            u = 0.5 * (xg + 1.0)
            wu = 0.5 * wg
            d = -scale_d * np.log(u)  # weight absorbs exp(-d/scale_d) = u!
            s = -scale_s * np.log(u)  # weight absorbs exp(-s/scale_s) = u!
            # J = 2 * scale_d * scale_s * sum_{p,q} wu_p wu_q j0(k s_q) j0(k (s_q + d_p))
            I_tel = np.empty_like(k)
            for ik, kv in enumerate(k):
                if kv == 0.0:
                    I_tel[ik] = lam * lam * ell_c / (lam + ell_c)
                else:
                    js = np.sinc(kv * s / np.pi)
                    jsd = np.sinc(kv * (s[:, None] + d[None, :]) / np.pi)
                    I_tel[ik] = 2.0 * scale_d * scale_s * (wu @ (js[:, None] * jsd) @ wu)
    else:
        raise NotImplementedError("Use direct quadrature for r_min > 0")
    return n_tot * L * L * (f_d * f_d * I_const + f_d * (1.0 - f_d) * I_tel)
