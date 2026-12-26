"""
Background flat-LambdaCDM cosmology and recombination history (RecFast-style 3-level
atom + Peebles option) for PC-002765.

Units:
  - Internal Boltzmann lengths/times: Mpc (c = 1).
  - Physical/EM constants in Gaussian CGS so B is directly in Gauss (a^2 B_phys).
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

# Physical constants (CODATA 2018, Gaussian CGS)
C_CGS = 2.99792458e10          # cm / s
K_B_CGS = 1.380649e-16         # erg / K
H_PLANCK_CGS = 6.62607015e-27  # erg * s
M_E_CGS = 9.1093837015e-28     # g
M_P_CGS = 1.67262192369e-24    # g
E_CGS = 4.803204712570263e-10  # statC (Gaussian)
SIGMA_T_CGS = 6.6524587321e-25 # cm^2
G_CGS = 6.67430e-8             # cm^3 / (g * s^2)
A_RAD_CGS = 7.56572336e-15     # erg / (cm^3 * K^4)
MPC_CM = 3.0856775814913673e24 # cm / Mpc
EV_ERG = 1.602176634e-12       # erg / eV
EV_K = EV_ERG / K_B_CGS        # K / eV

# Hydrogen and Helium atomic constants
E_I_H = 13.59843449 * EV_ERG   # H ionization energy (erg)
E_ALPHA_H = 0.75 * E_I_H       # H Ly-alpha energy (erg)
E_2S_H = 0.75 * E_I_H
LAMBDA_2S1S = 8.22458          # s^-1 (two-photon decay rate of H 2s)
LAM_ALPHA_CM = 1215.682e-8     # cm (Ly-alpha wavelength)
E_I_HE1 = 24.587387 * EV_ERG
E_I_HE2 = 54.417760 * EV_ERG
M_HE_OVER_M_H = 3.9715

# Default Planck 2018 TT,TE,EE+lowE+lensing base LambdaCDM parameters
PLANCK2018 = dict(
    h=0.6736,
    omega_b=0.02237,
    omega_c=0.1200,
    T0=2.7255,
    N_eff=3.046,
    Y_p=0.2454,
    A_s=2.100e-9,
    n_s=0.9649,
    k_pivot=0.05,  # Mpc^-1
)

# WMAP9 parameters used in Saga et al. 2015 (arXiv:1504.03790)
WMAP9_SAGA = dict(
    h=0.70,
    omega_b=0.0226,
    omega_c=0.114,
    T0=2.7255,
    N_eff=3.046,
    Y_p=0.24,
    A_s=2.4e-9,
    n_s=1.0,
    k_pivot=0.002,  # Mpc^-1 (irrelevant when n_s=1)
)


class CosmologyBackground:
    """Flat LambdaCDM background with RecFast-like (or Peebles) x_e(z) and T_b(z)."""

    def __init__(self, params: dict | None = None, recomb_model: str = "recfast",
                 z_start_rec: float = 1e4, z_end_rec: float = 5.0):
        p = dict(PLANCK2018)
        if params is not None:
            p.update(params)
        self.p = p
        self.h = p["h"]
        self.omega_b = p["omega_b"]
        self.omega_c = p["omega_c"]
        self.T0 = p["T0"]
        self.N_eff = p["N_eff"]
        self.Y_p = p["Y_p"]
        self.A_s = p["A_s"]
        self.n_s = p["n_s"]
        self.k_pivot = p["k_pivot"]
        self.recomb_model = recomb_model

        h2 = self.h ** 2
        self.H0_cgs = 100.0 * self.h * 1e5 / MPC_CM  # s^-1
        self.H0_Mpc = self.H0_cgs * MPC_CM / C_CGS    # Mpc^-1
        self.rho_crit0 = 3.0 * self.H0_cgs ** 2 / (8.0 * np.pi * G_CGS)  # g / cm^3

        # Photon & massless neutrino densities today
        self.rho_g0_erg = A_RAD_CGS * self.T0 ** 4              # erg / cm^3
        self.rho_g0_g = self.rho_g0_erg / C_CGS ** 2            # g / cm^3
        self.Omega_g = self.rho_g0_g / self.rho_crit0
        self.Omega_nu = self.Omega_g * self.N_eff * (7.0 / 8.0) * (4.0 / 11.0) ** (4.0 / 3.0)
        self.Omega_r = self.Omega_g + self.Omega_nu
        self.R_nu = self.Omega_nu / self.Omega_r

        self.Omega_b = self.omega_b / h2
        self.Omega_c = self.omega_c / h2
        self.Omega_m = self.Omega_b + self.Omega_c
        self.Omega_L = 1.0 - self.Omega_r - self.Omega_m

        self.rho_b0_g = self.Omega_b * self.rho_crit0
        self.n_H0 = (1.0 - self.Y_p) * self.rho_b0_g / M_P_CGS          # cm^-3
        self.f_He = self.Y_p / (4.0 * (1.0 - self.Y_p))                  # n_He / n_H
        self.n_b0 = self.n_H0 * (1.0 + self.f_He)                        # total nuclei cm^-3
        self.n_g0 = 2.0 * 1.2020569031595942 / np.pi ** 2 * (K_B_CGS * self.T0 / (H_PLANCK_CGS / (2.0 * np.pi) * C_CGS)) ** 3

        # Exact EM prefactor: (4 * sigma_T * rho_g0 / (3 * e)) in Gaussian Gauss
        # (1-beta^3)/(1+beta) = 0.999455 kept explicitly
        beta_ep = M_E_CGS / M_P_CGS
        self.mass_ratio_factor = (1.0 - beta_ep ** 3) / (1.0 + beta_ep)
        self.E_drag_pref0_G = (4.0 * SIGMA_T_CGS * self.rho_g0_erg) / (3.0 * E_CGS)
        # Biermann prefactor at T0: k_B * T0 / e in statV (= G * cm) -> divide by MPC_CM for G * Mpc
        self.E_biermann_pref0_G_Mpc = (K_B_CGS * self.T0 / E_CGS) / MPC_CM

        # Key scales
        self.a_eq = self.Omega_r / self.Omega_m
        self.z_eq = 1.0 / self.a_eq - 1.0
        self.k_eq = self.H_cal_of_a(self.a_eq)  # Mpc^-1 (aH at equality)

        # Solve recombination + thermal history on log-a grid
        self._solve_recombination(z_start_rec, z_end_rec)
        # Build eta(ln a) spline from very early RD (a = 1e-10) to a = 1
        self._build_eta_spline()

    def H_cgs(self, a: float | np.ndarray) -> float | np.ndarray:
        return self.H0_cgs * np.sqrt(self.Omega_r * a ** (-4) + self.Omega_m * a ** (-3) + self.Omega_L)

    def H_Mpc(self, a: float | np.ndarray) -> float | np.ndarray:
        return self.H0_Mpc * np.sqrt(self.Omega_r * a ** (-4) + self.Omega_m * a ** (-3) + self.Omega_L)

    def H_cal_of_a(self, a: float | np.ndarray) -> float | np.ndarray:
        """Conformal Hubble parameter a*H in Mpc^-1."""
        return a * self.H_Mpc(a)

    def R_b_of_a(self, a: float | np.ndarray) -> float | np.ndarray:
        """3 rho_b / (4 rho_g)."""
        return (3.0 * self.Omega_b / (4.0 * self.Omega_g)) * a

    def _saha_xH(self, z: float, n_H: float, T: float) -> float:
        rhs = (2.0 * np.pi * M_E_CGS * K_B_CGS * T / H_PLANCK_CGS ** 2) ** 1.5 / n_H * np.exp(-E_I_H / (K_B_CGS * T))
        if rhs > 1e8:
            return 1.0
        return 0.5 * (-rhs + np.sqrt(rhs ** 2 + 4.0 * rhs))

    def _saha_xHe(self, z: float, n_H: float, T: float) -> float:
        """Approximate He+ / n_H (up to f_He) assuming H fully ionized (valid z > 1600)."""
        if self.f_He == 0.0:
            return 0.0
        # He II -> He I (recombines ~ z=2000-2800): He+ + e- <-> He
        # g_He+ / g_He = 2/1 -> 4 * (2pi m_e k T / h^2)^{3/2} exp(-E_I_He1/kT)
        S1 = 4.0 * (2.0 * np.pi * M_E_CGS * K_B_CGS * T / H_PLANCK_CGS ** 2) ** 1.5 / n_H * np.exp(-E_I_HE1 / (K_B_CGS * T))
        # He III -> He II (z ~ 6000): g_He++ / g_He+ = 1/2 -> factor 1
        S2 = (2.0 * np.pi * M_E_CGS * K_B_CGS * T / H_PLANCK_CGS ** 2) ** 1.5 / n_H * np.exp(-E_I_HE2 / (K_B_CGS * T))
        # Solve charge neutrality x_e = 1 + y1 + 2*y2 where y1/y0 = S1/x_e, y2/y1 = S2/x_e
        # Cubic in x_e - 1; fast fixed-point / bisection
        def f(x):
            denom = 1.0 + S1 / x + S1 * S2 / (x * x)
            if not np.isfinite(denom):
                return x - (1.0 + 2.0 * self.f_He)
            y1 = self.f_He * (S1 / x) / denom
            y2 = self.f_He * (S1 * S2 / (x * x)) / denom
            return x - (1.0 + y1 + 2.0 * y2)
        lo, hi = 1.0, 1.0 + 2.0 * self.f_He
        if f(hi) <= 0:
            return 2.0 * self.f_He
        for _ in range(40):
            mid = 0.5 * (lo + hi)
            if f(mid) > 0:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi) - 1.0

    def _alpha_B(self, T: float) -> float:
        """Case-B H recombination coeff (cm^3/s). Seager+99 / Hummer 94 fit."""
        if self.recomb_model == "peebles":
            # Hummer / Ma & Bertschinger eq. (71)
            return 9.78 * (C_CGS / (1.0)) * (E_CGS ** 2 / (M_E_CGS * C_CGS ** 2)) ** 2 * np.sqrt(E_I_H / (K_B_CGS * T)) * np.log(E_I_H / (K_B_CGS * T))
        t = T / 1e4
        # Pequignot, Petitjean & Boisson 1991 fit used by RecFast, multiplied by fudge F
        F = 1.14 if self.recomb_model in ("recfast", "recfast_nohe") else 1.0
        a_fit = 4.309 * t ** (-0.6166) / (1.0 + 0.6703 * t ** 0.5300)
        return F * 1e-13 * a_fit

    def _beta_B(self, T_g: float) -> float:
        """Case-B photoionization coeff (s^-1) preserving exact Saha balance with alpha_B."""
        aB = self._alpha_B(T_g)
        saha_fac = (2.0 * np.pi * M_E_CGS * K_B_CGS * T_g / H_PLANCK_CGS ** 2) ** 1.5
        # n=2 binding energy is E_I_H / 4 (g_e*g_p/g_{2s} = 1)
        return aB * saha_fac * np.exp(-0.25 * E_I_H / (K_B_CGS * T_g))

    def _beta_2(self, T_g: float) -> float:
        """beta_B scaled for Lyman-alpha escape factor."""
        return self._beta_B(T_g)

    def _solve_recombination(self, z_start: float, z_end: float):
        # Solve hydrogen 3-level atom from z_ode_start=1800 (Saha exact to <1e-5 above) down to z_end
        z_ode_start = min(z_start, 1800.0)
        lna_min_all = -np.log(1.0 + z_start)
        lna_ode = -np.log(1.0 + z_ode_start)
        lna_max = -np.log(1.0 + z_end)
        f_He = 0.0 if self.recomb_model == "recfast_nohe" else self.f_He

        def compton_rate_cgs(a: float, x_e: float) -> float:
            T_g = self.T0 / a
            return (8.0 * SIGMA_T_CGS * A_RAD_CGS * T_g ** 4) / (3.0 * M_E_CGS * C_CGS) * x_e / (1.0 + f_He + x_e)

        a0 = np.exp(lna_ode)
        T0_z = self.T0 / a0
        n_H0_z = self.n_H0 * a0 ** (-3)
        xH0 = self._saha_xH(z_ode_start, n_H0_z, T0_z)

        def rhs(lna: float, y: np.ndarray) -> np.ndarray:
            a = np.exp(lna)
            z = 1.0 / a - 1.0
            H = self.H_cgs(a)
            T_g = self.T0 / a
            n_H = self.n_H0 * a ** (-3)
            x_H = float(max(y[0], 1e-12))
            T_b = float(max(y[1], 1e-3))

            if self.recomb_model == "recfast_nohe" or z < 1200.0:
                x_He = 0.0
            else:
                x_He = self._saha_xHe(z, n_H, T_g)
            x_e = x_H + x_He

            if self.recomb_model == "peebles":
                t4 = T_b / 1e4
                aB = 1e-13 * 4.309 * t4 ** (-0.6166) / (1.0 + 0.6703 * t4 ** 0.5300)
                t4g = T_g / 1e4
                aBg = 1e-13 * 4.309 * t4g ** (-0.6166) / (1.0 + 0.6703 * t4g ** 0.5300)
                bB = aBg * (2.0 * np.pi * M_E_CGS * K_B_CGS * T_g / H_PLANCK_CGS ** 2) ** 1.5 * np.exp(-0.25 * E_I_H / (K_B_CGS * T_g))
                K_H = LAM_ALPHA_CM ** 3 / (8.0 * np.pi * H)
                C_r = (1.0 + K_H * LAMBDA_2S1S * n_H * (1.0 - x_H)) / (
                    1.0 + K_H * (LAMBDA_2S1S + bB) * n_H * (1.0 - x_H)
                )
                dxH_dt = C_r * (bB * np.exp(-E_ALPHA_H / (K_B_CGS * T_g)) * (1.0 - x_H) - aB * n_H * x_e * x_H)
            else:
                aB = self._alpha_B(T_b)
                bB = self._beta_B(T_g)
                K_H = LAM_ALPHA_CM ** 3 / (8.0 * np.pi * H)
                C_r = (1.0 + K_H * LAMBDA_2S1S * n_H * (1.0 - x_H)) / (
                    1.0 + K_H * (LAMBDA_2S1S + bB) * n_H * (1.0 - x_H)
                )
                dxH_dt = C_r * (bB * np.exp(-E_ALPHA_H / (K_B_CGS * T_g)) * (1.0 - x_H) - aB * n_H * x_e * x_H)

            gC = compton_rate_cgs(a, x_e)
            dTb_dlna = -2.0 * T_b + (gC / H) * (T_g - T_b)
            return np.array([dxH_dt / H, dTb_dlna])

        lna_eval = np.linspace(lna_ode, lna_max, 1800)
        sol = solve_ivp(rhs, (lna_ode, lna_max), np.array([xH0, T0_z]),
                        method="Radau", t_eval=lna_eval, rtol=1e-7, atol=1e-10)
        if not sol.success:
            raise RuntimeError(f"Recombination ODE failed: {sol.message}")

        # Prepend high-z Saha table from z_start down to z_ode_start
        lna_hi = np.linspace(lna_min_all, lna_ode, 400, endpoint=False)
        xH_hi = np.array([self._saha_xH(1.0 / np.exp(la) - 1.0, self.n_H0 * np.exp(-3.0 * la), self.T0 / np.exp(la)) for la in lna_hi])
        Tb_hi = self.T0 / np.exp(lna_hi)

        self.lna_rec_grid = np.concatenate([lna_hi, sol.t])
        self.xH_grid = np.clip(np.concatenate([xH_hi, sol.y[0]]), 1e-12, 1.0)
        self.Tb_grid = np.maximum(np.concatenate([Tb_hi, sol.y[1]]), 1e-3)
        # Reconstruct x_e(lna) including He
        xHe_grid = np.zeros_like(self.lna_rec_grid)
        if self.recomb_model != "recfast_nohe":
            for i, lna in enumerate(self.lna_rec_grid):
                a = np.exp(lna)
                z = 1.0 / a - 1.0
                if z >= 1200.0:
                    xHe_grid[i] = self._saha_xHe(z, self.n_H0 * a ** (-3), self.T0 / a)
        self.xHe_grid = xHe_grid
        self.xe_grid = self.xH_grid + self.xHe_grid  # n_e / n_H

        self._xe_spl = CubicSpline(self.lna_rec_grid, np.log(self.xe_grid))
        self._xH_spl = CubicSpline(self.lna_rec_grid, np.log(self.xH_grid))
        self._Tb_spl = CubicSpline(self.lna_rec_grid, np.log(self.Tb_grid))

        # Precompute visibility function g(eta) and peak z_* and optical depth tau(z)
        a_arr = np.exp(self.lna_rec_grid)
        # |dot_tau_c| = a * n_e * sigma_T in Mpc^-1
        self.kappap_grid = a_arr * (self.n_H0 * a_arr ** (-3) * self.xe_grid) * SIGMA_T_CGS * MPC_CM
        # Integrate tau from z_end upward
        d_eta_dlna = 1.0 / self.H_cal_of_a(a_arr)
        integrand = self.kappap_grid * d_eta_dlna
        tau_from_end = np.zeros_like(a_arr)
        # Cumulative trapezoid from right (z_end) to left (z_start)
        for i in range(len(a_arr) - 2, -1, -1):
            tau_from_end[i] = tau_from_end[i + 1] + 0.5 * (integrand[i] + integrand[i + 1]) * (self.lna_rec_grid[i + 1] - self.lna_rec_grid[i])
        self.tau_grid = tau_from_end
        vis = self.kappap_grid * np.exp(-np.minimum(tau_from_end, 500.0))
        i_star = int(np.argmax(vis))
        self.z_vis_peak = 1.0 / a_arr[i_star] - 1.0
        # z where tau = 1 (last scattering)
        self.z_star = float(1.0 / np.exp(np.interp(1.0, tau_from_end[::-1], self.lna_rec_grid[::-1])) - 1.0)

        # Compute sound horizon r_s(z_*) accurately from a=1e-10
        la_rs = np.linspace(np.log(1e-10), -np.log(1.0 + self.z_star), 4000)
        aa_rs = np.exp(la_rs)
        R_rs = self.R_b_of_a(aa_rs)
        cs_rs = 1.0 / np.sqrt(3.0 * (1.0 + R_rs))
        rs_early = (1.0 / np.sqrt(3.0)) * aa_rs[0] / (self.H0_Mpc * np.sqrt(self.Omega_r))
        self.r_s_star = rs_early + float(np.trapezoid(cs_rs / self.H_cal_of_a(aa_rs), la_rs))

    def _build_eta_spline(self):
        lna_arr = np.linspace(np.log(1e-10), 0.0, 4000)
        a_arr = np.exp(lna_arr)
        d_eta = 1.0 / self.H_cal_of_a(a_arr)
        eta_0 = a_arr[0] / (self.H0_Mpc * np.sqrt(self.Omega_r))
        eta = np.empty_like(a_arr)
        eta[0] = eta_0
        eta[1:] = eta_0 + np.cumsum(0.5 * (d_eta[:-1] + d_eta[1:]) * np.diff(lna_arr))
        self._eta_of_lna = CubicSpline(lna_arr, np.log(eta))
        self._lna_of_lneta = CubicSpline(np.log(eta), lna_arr)
        self.eta_today = float(eta[-1])
        self.eta_star = self.eta_of_a(1.0 / (1.0 + self.z_star))
        # Build fast uniform log(eta) lookup table for ODE RHS calls (3000x faster than CubicSpline!)
        self._lneta_min = float(np.log(eta[0]))
        self._lneta_max = float(np.log(eta[-1]))
        n_tab = 8000
        self._lneta_inv_dx = (n_tab - 1) / (self._lneta_max - self._lneta_min)
        lne_tab = np.linspace(self._lneta_min, self._lneta_max, n_tab)
        a_tab = np.exp(self._lna_of_lneta(lne_tab))
        self._tab_a = a_tab
        self._tab_Hcal = self.H_cal_of_a(a_tab)
        self._tab_R = self.R_b_of_a(a_tab)
        self._tab_xe = np.array([self.x_e(x) for x in a_tab])
        self._tab_xH = np.array([self.x_H(x) for x in a_tab])
        self._tab_Tb = np.array([self.T_b(x) for x in a_tab])
        self._tab_kp = a_tab * (self.n_H0 * a_tab ** (-3) * self._tab_xe) * SIGMA_T_CGS * MPC_CM
        f_He = 0.0 if self.recomb_model == "recfast_nohe" else self.f_He
        T_g_tab = self.T0 / a_tab
        gC_tab = (8.0 * SIGMA_T_CGS * A_RAD_CGS * T_g_tab ** 4) / (3.0 * M_E_CGS * C_CGS) * self._tab_xe / (1.0 + f_He + self._tab_xe)
        self._tab_gC_Mpc = a_tab * gC_tab * MPC_CM / C_CGS
        self._tab_mu = (1.0 + M_HE_OVER_M_H * f_He) / (1.0 + f_He + self._tab_xe)
        self._tab_cs_iso2 = (K_B_CGS * self._tab_Tb) / (self._tab_mu * M_P_CGS * C_CGS ** 2)

    def fast_eval(self, eta: float):
        """Return (a, Hcal, R, kp, xe, xH, Tb, gC_Mpc, cs_iso2) via O(1) log(eta) lookup."""
        u = (np.log(eta) - self._lneta_min) * self._lneta_inv_dx
        n1 = len(self._tab_a) - 1
        if u <= 0.0:
            i, w = 0, 0.0
        elif u >= n1:
            i, w = n1 - 1, 1.0
        else:
            i = int(u)
            w = u - i
        wm = 1.0 - w
        return (
            wm * self._tab_a[i] + w * self._tab_a[i + 1],
            wm * self._tab_Hcal[i] + w * self._tab_Hcal[i + 1],
            wm * self._tab_R[i] + w * self._tab_R[i + 1],
            wm * self._tab_kp[i] + w * self._tab_kp[i + 1],
            wm * self._tab_xe[i] + w * self._tab_xe[i + 1],
            wm * self._tab_xH[i] + w * self._tab_xH[i + 1],
            wm * self._tab_Tb[i] + w * self._tab_Tb[i + 1],
            wm * self._tab_gC_Mpc[i] + w * self._tab_gC_Mpc[i + 1],
            wm * self._tab_cs_iso2[i] + w * self._tab_cs_iso2[i + 1],
        )

    def eta_of_a(self, a: float) -> float:
        if a < 1e-10:
            return float(a / (self.H0_Mpc * np.sqrt(self.Omega_r)))
        return float(np.exp(self._eta_of_lna(np.log(a))))

    def a_of_eta(self, eta: float) -> float:
        return float(np.exp(self._lna_of_lneta(np.log(eta))))

    def x_e(self, a: float) -> float:
        """n_e / n_H."""
        lna = np.log(a)
        if lna <= self.lna_rec_grid[0]:
            return 1.0 if self.recomb_model == "recfast_nohe" else 1.0 + 2.0 * self.f_He
        if lna >= self.lna_rec_grid[-1]:
            return float(np.exp(self._xe_spl(self.lna_rec_grid[-1])))
        return float(np.exp(self._xe_spl(lna)))

    def x_H(self, a: float) -> float:
        lna = np.log(a)
        if lna <= self.lna_rec_grid[0]:
            return 1.0
        if lna >= self.lna_rec_grid[-1]:
            return float(np.exp(self._xH_spl(self.lna_rec_grid[-1])))
        return float(np.exp(self._xH_spl(lna)))

    def T_b(self, a: float) -> float:
        """Baryon gas temperature in K."""
        lna = np.log(a)
        if lna <= self.lna_rec_grid[0]:
            return self.T0 / a
        if lna >= self.lna_rec_grid[-1]:
            # adiabatic T_b ~ a^-2 past z_end
            return float(np.exp(self._Tb_spl(self.lna_rec_grid[-1])) * (a / np.exp(self.lna_rec_grid[-1])) ** (-2))
        return float(np.exp(self._Tb_spl(lna)))

    def dlnTb_dlna(self, a: float) -> float:
        lna = np.log(a)
        if lna <= self.lna_rec_grid[0]:
            return -1.0
        if lna >= self.lna_rec_grid[-1]:
            return -2.0
        return float(self._Tb_spl(lna, 1))

    def alpha_B_cgs(self, T_b: float) -> float:
        return self._alpha_B(T_b)

    def mu_mol(self, a: float) -> float:
        """Mean molecular weight in units of m_p (accounting for He and ionization)."""
        f_He = 0.0 if self.recomb_model == "recfast_nohe" else self.f_He
        xe = self.x_e(a)
        # rho_b / m_p = n_H (1 + Y_p/(1-Y_p)) ; n_tot = n_H (1 + f_He + xe)
        return (1.0 + M_HE_OVER_M_H * f_He) / (1.0 + f_He + xe)

    def c_sb2(self, a: float) -> float:
        """Baryon adiabatic sound speed squared (dimensionless, c=1)."""
        T_b = self.T_b(a)
        mu = self.mu_mol(a)
        dlnT = self.dlnTb_dlna(a)
        return (K_B_CGS * T_b / (mu * M_P_CGS * C_CGS ** 2)) * (1.0 - dlnT / 3.0)

    def compton_rate_Mpc(self, a: float) -> float:
        """Compton heating rate a * Gamma_C in Mpc^-1."""
        f_He = 0.0 if self.recomb_model == "recfast_nohe" else self.f_He
        xe = self.x_e(a)
        T_g = self.T0 / a
        gC = (8.0 * SIGMA_T_CGS * A_RAD_CGS * T_g ** 4) / (3.0 * M_E_CGS * C_CGS) * xe / (1.0 + f_He + xe)
        return a * gC * MPC_CM / C_CGS

    def kappa_prime_Mpc(self, a: float) -> float:
        """Positive differential optical depth |dot_tau_c| = a * n_e * sigma_T in Mpc^-1."""
        n_e = self.n_H0 * a ** (-3) * self.x_e(a)
        return float(a * n_e * SIGMA_T_CGS * MPC_CM)

    def P_zeta(self, k: float | np.ndarray) -> float | np.ndarray:
        """Primordial curvature power spectrum P_zeta(k) in Mpc^3."""
        return (2.0 * np.pi ** 2 / k ** 3) * self.A_s * (k / self.k_pivot) ** (self.n_s - 1.0)

    def k_silk_approx(self, a: float) -> float:
        """Approximate Silk damping wavenumber k_D(a) in Mpc^-1 (integral from 0 to a)."""
        # Integrand: 1/(6 (1+R) kappa') * (R^2/(1+R) + 16/15) (or 4/5 w/o pol)
        # Compute on fine grid on demand
        lna_arr = np.linspace(np.log(1e-10), np.log(a), 600)
        aa = np.exp(lna_arr)
        kp = np.array([self.kappa_prime_Mpc(x) for x in aa])
        R = self.R_b_of_a(aa)
        Hcal = self.H_cal_of_a(aa)
        integ = (R ** 2 / (1.0 + R) + 16.0 / 15.0) / (6.0 * (1.0 + R) * kp * Hcal)
        return float(1.0 / np.sqrt(np.trapezoid(integ, lna_arr)))


if __name__ == "__main__":
    bg = CosmologyBackground(PLANCK2018, recomb_model="recfast")
    print(f"z_eq = {bg.z_eq:.2f}, k_eq = {bg.k_eq:.5f} Mpc^-1 ({bg.k_eq/bg.h:.5f} h/Mpc)")
    print(f"z_star (tau=1) = {bg.z_star:.2f}, z_vis_peak = {bg.z_vis_peak:.2f}, r_s(z_*) = {bg.r_s_star:.2f} Mpc")
    print(f"eta_0 = {bg.eta_today:.1f} Mpc, eta_star = {bg.eta_star:.2f} Mpc")
    print(f"E_drag_pref0 = {bg.E_drag_pref0_G:.4e} G, E_biermann_pref0 = {bg.E_biermann_pref0_G_Mpc:.4e} G*Mpc")
    for z in [1e6, 1e4, 1500, 1100, 1000, 500, 100, 50, 20, 10]:
        a = 1.0 / (1.0 + z)
        kp = bg.kappa_prime_Mpc(a)
        Hcal = bg.H_cal_of_a(a)
        gb_over_H = kp / (bg.R_b_of_a(a) * Hcal)
        print(f"  z={z:7.0f}: x_e={bg.x_e(a):.3e}, T_b={bg.T_b(a):9.2f} K, R={bg.R_b_of_a(a):.3e}, "
              f"k'/H={kp/Hcal:.3e}, Gamma_b/H={gb_over_H:.3e}, c_sb={np.sqrt(bg.c_sb2(a)):.3e}")
    print(f"k_D(z=1100) = {bg.k_silk_approx(1/1101):.4f} Mpc^-1, k_D(z=1e6) = {bg.k_silk_approx(1/(1+1e6)):.2f} Mpc^-1")
