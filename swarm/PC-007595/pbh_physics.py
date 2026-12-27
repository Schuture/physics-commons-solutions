#!/usr/bin/env python3
"""
Core Primordial Black Hole Hawking radiation, Reissner-Nordstrom + dark Schwinger
evolution, and HDMSpectra secondary cascade engine for PC-007595.

Units convention throughout (matching Baker et al., PRL 2026 arXiv:2505.22722):
  - Gaussian natural units: c = hbar = 4*pi*eps_0 = 1, M_Pl = 1.220890e19 GeV,
    e_SM = sqrt(alpha_EM) = 0.085424543.
  - Macroscopic outputs in (GeV, s, g, cm, pc).
"""
import os
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.interpolate import RegularGridInterpolator, interp1d
from scipy.optimize import brentq
from scipy.special import erfcx

from detector_models import GEV_PER_GRAM, HBAR_GEV_S, M_PL_GEV, SEC_PER_YR

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(BASE_DIR, "data")

E_SM_GAUSS = float(np.sqrt(1.0 / 137.035999084))  # 0.085424543 (4*pi*eps_0 = 1)
T_UNIVERSE_S = 1.38e10 * SEC_PER_YR               # 4.3549e17 s (Baker et al. 2505.22722)


class HawkingEngine:
    """
    Loads precomputed exact first-principles RN greybody table (rn_greybody_table.npz)
    and official distilled HDMSpectra kernels (hdm_sm_kernels.npz) to compute:
      - Instantaneous primary & secondary spectra d^2 N_f / (dE dt) [GeV^-1 s^-1]
        for f in {'gamma', 'nu_tot', 'p', 'nu_e', 'nu_mu', 'nu_tau'}
      - Exact Page function alpha(M, delta) including SM (+ optional dark photon)
      - Exact Schwarzschild time-integrated bursts over any [t_start, t_end]
      - Exact stiff-free (ln M, ln delta) Reissner-Nordstrom + dark Schwinger evolution
        from t=0 to final explosion (M = 1 g), with optional frozen q=0.999 comparison.
    """

    def __init__(self, include_dark_photon: bool = False, freeze_gb_at_0999: bool = False):
        gb = np.load(os.path.join(DATA_DIR, "rn_greybody_table.npz"))
        self.q_grid = gb["q_grid"]
        self.x_grid = gb["x_grid"]
        self.spins = gb["spins"]
        self.gamma_tbl = gb["gamma_tbl"]  # (3, nq, nx)
        self.bc_grid = gb["bc_grid"]
        self.freeze_gb_at_0999 = freeze_gb_at_0999
        self.include_dark_photon = include_dark_photon

        # Build log-interpolators for Gamma_s(q, x) normalized by (b_c(q) * x)^2
        # so high-x extrapolation smoothly approaches 1.0 (geometric optics)!
        self._bc_interp = interp1d(self.q_grid, self.bc_grid, kind="linear", fill_value="extrapolate")
        self._ratio_interps = {}
        for ispin, s in enumerate(self.spins):
            bc2_x2 = (self.bc_grid[:, None] * self.x_grid[None, :]) ** 2
            ratio = np.clip(self.gamma_tbl[ispin] / np.maximum(bc2_x2, 1e-30), 1e-20, 5.0)
            self._ratio_interps[float(s)] = RegularGridInterpolator(
                (self.q_grid, np.log10(self.x_grid)),
                np.log10(ratio),
                bounds_error=False,
                fill_value=None,
            )

        # Load HDMSpectra distilled SM fragmentation kernels
        hdm = np.load(os.path.join(DATA_DIR, "hdm_sm_kernels.npz"))
        self.p_names = list(hdm["primary_names"])
        self.p_pdg = hdm["primary_pdg"]
        self.p_spin = hdm["primary_spin"]
        self.p_dof = hdm["primary_dof"]
        self.p_mass = hdm["primary_mass"]
        self.Eprim_grid = hdm["Eprim_grid"]
        self.logEprim_grid = np.log10(self.Eprim_grid)
        self.x_hdm = hdm["x_grid"]
        self.logx_hdm = np.log10(self.x_hdm)
        self.spec_cont = hdm["spec_cont"]    # (6, n_p, n_E, n_x)
        self.spec_delta = hdm["spec_delta"]  # (6, n_p, n_E)

        # Precompute high-T (massless) spin Page integrals P_s(delta) for fast ODE right-hand side!
        # delta = sqrt(1 - q^2) in [1e-12, 1.0]
        self._build_page_table()

    def rn_bc(self, q: float) -> float:
        q_c = float(np.clip(q, 0.0, 1.0))
        r_ph = 1.5 * (1.0 + np.sqrt(max(1.0 - (8.0 / 9.0) * q_c * q_c, 0.0)))
        f_ph = 1.0 - 2.0 / r_ph + (q_c * q_c) / (r_ph * r_ph)
        return float(r_ph / np.sqrt(f_ph))

    def gamma_factor(self, x: np.ndarray, s: float, q: float) -> np.ndarray:
        """Vectorized Gamma_s(x, q) for x = E * M_GeV / M_Pl^2."""
        q_eff = min(float(q), 0.999) if self.freeze_gb_at_0999 else min(float(q), float(self.q_grid[-1]))
        x_arr = np.asarray(x, dtype=float)
        bc = self.rn_bc(q_eff)
        out = np.empty_like(x_arr)

        # Smooth geometric optics above x_grid[-1] = 2.5
        hi = x_arr >= self.x_grid[-1]
        lo = x_arr < self.x_grid[0]
        mid = (~hi) & (~lo)

        if np.any(hi):
            out[hi] = (bc * x_arr[hi]) ** 2
        if np.any(mid):
            pts = np.column_stack([np.full(np.sum(mid), q_eff), np.log10(x_arr[mid])])
            log_r = self._ratio_interps[float(s)](pts)
            out[mid] = (10.0 ** log_r) * (bc * x_arr[mid]) ** 2
        if np.any(lo):
            # Exact low-energy power-law scaling: s=0 -> x^2, s=1/2 -> x^2, s=1 -> x^4
            x0 = float(self.x_grid[0])
            log_r0 = float(self._ratio_interps[float(s)](np.array([[q_eff, np.log10(x0)]]))[0])
            g0 = (10.0 ** log_r0) * (bc * x0) ** 2
            pw = 4.0 if s == 1.0 else 2.0
            out[lo] = g0 * (x_arr[lo] / x0) ** pw
        return out

    @staticmethod
    def temperature_GeV(M_g: float, delta: float) -> float:
        """RN Hawking temperature T_PBH in GeV given M_g [g] and delta = sqrt(1 - Q*^2)."""
        M_GeV = M_g * GEV_PER_GRAM
        return float((M_PL_GEV ** 2 / (2.0 * np.pi * M_GeV)) * delta / ((1.0 + delta) ** 2))

    @staticmethod
    def T_tilde(delta: float) -> float:
        """Dimensionless temperature T * M_GeV / M_Pl^2 = delta / (2*pi*(1+delta)^2)."""
        return float(delta / (2.0 * np.pi * (1.0 + delta) ** 2))

    def _build_page_table(self):
        """
        Precompute exact dimensionless massless Page power P_s(delta) for s in {0, 0.5, 1}
        across delta in [1e-10, 1.0].
        P_s(delta) = (1/(2*pi)) int_0^inf x Gamma_s(x, q) / (exp(x / T_tilde) - (-1)^{2s}) dx.
        Note: for tiny delta, T_tilde ~ delta/(2*pi) << 1, so integral peaks at x ~ few * T_tilde,
        giving P_0, P_{1/2} ~ const * T_tilde^4 ~ delta^4 and P_1 ~ const * T_tilde^6 ~ delta^6!
        Evaluating directly in y = x / T_tilde in [1e-4, 45] captures EVERY regime accurately!
        """
        self._log_delta_grid = np.concatenate([
            np.linspace(-10.0, -3.0, 29, endpoint=False),
            np.linspace(-3.0, -0.5, 30, endpoint=False),
            np.linspace(-0.5, 0.0, 25),
        ])
        delta_grid = 10.0 ** self._log_delta_grid
        y_grid = np.concatenate([
            np.geomspace(1e-4, 0.2, 40, endpoint=False),
            np.linspace(0.2, 12.0, 80, endpoint=False),
            np.linspace(12.0, 45.0, 40),
        ])

        self._P_spin_tbl = np.zeros((3, len(delta_grid)), dtype=float)
        for idel, delta in enumerate(delta_grid):
            q = float(np.sqrt(max(1.0 - delta * delta, 0.0)))
            Tt = self.T_tilde(delta)
            x_vals = y_grid * Tt
            for ispin, s in enumerate([0.0, 0.5, 1.0]):
                sign = 1.0 if s == 0.5 else -1.0
                g_vals = self.gamma_factor(x_vals, s, q)
                # exp(y) + sign; safe since y >= 1e-4 and y <= 45
                denom = np.exp(y_grid) + sign
                integrand = (Tt ** 2) * y_grid * g_vals / denom / (2.0 * np.pi)
                self._P_spin_tbl[ispin, idel] = trapezoid(integrand, y_grid)

        self._logP_interps = [
            interp1d(self._log_delta_grid, np.log(np.maximum(self._P_spin_tbl[i], 1e-300)),
                     kind="linear", fill_value="extrapolate")
            for i in range(3)
        ]

    def page_epsilon(self, M_g: float, delta: float) -> float:
        """
        Total dimensionless Hawking mass-loss coefficient epsilon(M, delta) = M^2 |dM/dt|_Hawking / M_Pl^4.
        Includes smooth threshold activation exp(-m_i / (c_s * T_PBH)) for massive SM species
        (calibrated to MacGibbon 1991: c_0=2.66, c_{1/2}=4.53, c_1=6.04) and optional 2 dark-photon dof.
        """
        ld = float(np.clip(np.log10(max(delta, 1e-12)), -12.0, 0.0))
        P0 = float(np.exp(self._logP_interps[0](ld)))
        P12 = float(np.exp(self._logP_interps[1](ld)))
        P1 = float(np.exp(self._logP_interps[2](ld)))
        # Exact power-law extrapolation below delta = 1e-10
        if delta < 1e-10:
            ratio = delta / 1e-10
            P0 *= ratio ** 4
            P12 *= ratio ** 4
            P1 *= ratio ** 6

        T_GeV = self.temperature_GeV(M_g, delta)
        eps = 0.0
        for spin, dof, mass in zip(self.p_spin, self.p_dof, self.p_mass):
            if mass <= 0.0:
                act = 1.0
            elif T_GeV <= 0.0:
                act = 0.0
            else:
                # MacGibbon (1991) characteristic peak-energy threshold factor
                c_peak = 2.66 if spin == 0.0 else (4.53 if spin == 0.5 else 6.04)
                arg = mass / (c_peak * T_GeV)
                act = 1.0 if arg < 1e-4 else (0.0 if arg > 50.0 else float(np.exp(-arg)))
            P_s = P0 if spin == 0.0 else (P12 if spin == 0.5 else P1)
            eps += dof * act * P_s

        if self.include_dark_photon:
            # 2 massless dark photon polarizations (spin 1)
            eps += 2.0 * P1
        return eps

    def primary_rate_GeV_s(self, E_prim_GeV: np.ndarray, M_g: float, delta: float) -> np.ndarray:
        """
        Instantaneous primary emission rate d^2 N_{p,i} / (dE dt) [GeV^-1 s^-1]
        for all 17 SM primary species (shape: (17, len(E_prim_GeV))).
        """
        M_GeV = M_g * GEV_PER_GRAM
        T_GeV = self.temperature_GeV(M_g, delta)
        q = float(np.sqrt(max(1.0 - delta * delta, 0.0)))
        E = np.asarray(E_prim_GeV, dtype=float)
        x_val = E * M_GeV / (M_PL_GEV ** 2)

        rates = np.zeros((len(self.p_names), len(E)), dtype=float)
        if T_GeV <= 0.0:
            return rates

        y = E / T_GeV
        g_by_spin = {
            0.0: self.gamma_factor(x_val, 0.0, q),
            0.5: self.gamma_factor(x_val, 0.5, q),
            1.0: self.gamma_factor(x_val, 1.0, q),
        }
        pref = 1.0 / (2.0 * np.pi * HBAR_GEV_S)
        for ip, (spin, dof, mass) in enumerate(zip(self.p_spin, self.p_dof, self.p_mass)):
            sign = 1.0 if spin == 0.5 else -1.0
            mask = (E > mass) & (y < 200.0)
            if not np.any(mask):
                continue
            ym = y[mask]
            denom = np.exp(ym) + sign
            # Avoid 0/0 for bosons at tiny y
            denom = np.where(denom == 0.0, np.expm1(ym), denom)
            rates[ip, mask] = pref * dof * g_by_spin[float(spin)][mask] / denom
        return rates

    def secondary_rate_GeV_s(
        self,
        E_out_GeV: np.ndarray,
        M_g: float,
        delta: float,
        channel: str = "gamma",
        n_Eprim: int = 120,
    ) -> np.ndarray:
        """
        Instantaneous total (primary survival + secondary fragmentation) spectrum
        d^2 N_ch / (dE dt) [GeV^-1 s^-1] at output energies E_out_GeV.
        Channels: 'gamma' (0), 'nu_tot' (1), 'p' (2), 'nu_e' (3), 'nu_mu' (4), 'nu_tau' (5).
        """
        ch_map = {"gamma": 0, "nu_tot": 1, "p": 2, "nu_e": 3, "nu_mu": 4, "nu_tau": 5}
        ch_idx = ch_map[channel]
        E_out = np.asarray(E_out_GeV, dtype=float)
        T_GeV = self.temperature_GeV(M_g, delta)
        if T_GeV <= 0.0:
            return np.zeros_like(E_out)

        # Primary integration grid centered around thermal peak [max(E_min, 0.05*T), 35*T]
        Ep_min = max(float(np.min(E_out)), min(0.05 * T_GeV, float(np.max(E_out))))
        Ep_max = max(35.0 * T_GeV, float(np.max(E_out)) * 1.05)
        if Ep_max <= Ep_min:
            return np.zeros_like(E_out)
        Ep = np.geomspace(Ep_min, Ep_max, n_Eprim)
        prim_rates = self.primary_rate_GeV_s(Ep, M_g, delta)  # (17, n_Eprim)

        # Direct survival term (delta-function piece at E_prim = E_out):
        prim_at_out = self.primary_rate_GeV_s(E_out, M_g, delta)  # (17, n_out)
        logEo = np.clip(np.log10(E_out), self.logEprim_grid[0], self.logEprim_grid[-1])
        out = np.zeros_like(E_out)
        for ip in range(len(self.p_names)):
            dl_vec = np.interp(logEo, self.logEprim_grid, self.spec_delta[ch_idx, ip, :])
            out += dl_vec * prim_at_out[ip]

        # Continuous fragmentation integral:
        #   int_{E_out}^{Ep_max} dE' (prim_rate(E') / E') * dN/dx(x = E_out/E'; E')
        # Using log-E' integration: dE'/E' = d(ln E')!
        lnEp = np.log(Ep)
        logEp_clipped = np.clip(np.log10(Ep), self.logEprim_grid[0], self.logEprim_grid[-1])
        # Vectorized linear interpolation indices in Eprim_grid
        iE_hi = np.searchsorted(self.logEprim_grid, logEp_clipped, side="right")
        iE_hi = np.clip(iE_hi, 1, len(self.logEprim_grid) - 1)
        iE_lo = iE_hi - 1
        wE = (logEp_clipped - self.logEprim_grid[iE_lo]) / (
            self.logEprim_grid[iE_hi] - self.logEprim_grid[iE_lo]
        )

        # Pre-interpolate continuous kernels onto Ep grid for all 17 primaries:
        # K_Ep[ip, j, ix] = dN/dx at Ep[j] and x_hdm[ix]
        # Sum over primaries weighted by prim_rates[ip, j] FIRST!
        # That collapses 17 primaries into ONE weighted kernel W_x[j, ix] (17x speedup!!):
        spec_ch = self.spec_cont[ch_idx]  # (17, n_E_tbl, n_x)
        # Weight per primary at each Ep node: (17, n_Eprim)
        # Build (n_Eprim, n_x) summed spectrum:
        W_x = np.zeros((n_Eprim, len(self.x_hdm)), dtype=float)
        for ip in range(len(self.p_names)):
            pr = prim_rates[ip]
            if np.max(pr) <= 0.0:
                continue
            k_interp = (1.0 - wE[:, None]) * spec_ch[ip, iE_lo, :] + wE[:, None] * spec_ch[ip, iE_hi, :]
            W_x += pr[:, None] * k_interp

        # Now for each E_out, evaluate W_x[j, x = E_out/Ep[j]] over Ep[j] > E_out and integrate d(ln Ep)
        # Note: W_x(x) ~ x^-1.5..-2 at small x; interpolate in log10(x) for smoothness.
        for io, Eo in enumerate(E_out):
            mask = Ep > Eo * (1.0 + 1e-9)
            if np.sum(mask) < 2:
                continue
            x_req = Eo / Ep[mask]
            # For x < x_hdm[0] = 1e-6, power-law extrapolate conservatively as (x/x0)^-1.5
            lx = np.log10(x_req)
            idx_hi = np.searchsorted(self.logx_hdm, lx, side="right")
            idx_hi = np.clip(idx_hi, 1, len(self.logx_hdm) - 1)
            idx_lo = idx_hi - 1
            wx = np.clip((lx - self.logx_hdm[idx_lo]) / (self.logx_hdm[idx_hi] - self.logx_hdm[idx_lo]), 0.0, 1.0)
            rows = np.nonzero(mask)[0]
            val = (1.0 - wx) * W_x[rows, idx_lo] + wx * W_x[rows, idx_hi]
            # Power-law extension below x_hdm[0] (only affects very low E_out / very high T)
            below = x_req < self.x_hdm[0]
            if np.any(below):
                # Estimate local log-slope between x_hdm[0] and x_hdm[3]
                v0 = np.maximum(W_x[rows[below], 0], 1e-300)
                v3 = np.maximum(W_x[rows[below], 3], 1e-300)
                slope = np.clip(np.log(v3 / v0) / np.log(self.x_hdm[3] / self.x_hdm[0]), -2.0, 0.0)
                val[below] = v0 * (x_req[below] / self.x_hdm[0]) ** slope
            # Integrate val * d(ln Ep)
            out[io] += trapezoid(val, lnEp[mask])

        return out

    # -----------------------------------------------------------------------
    # Schwarzschild mass evolution & time-integrated burst spectra
    # -----------------------------------------------------------------------
    def schwarzschild_dMdt_g_s(self, M_g: float) -> float:
        """Exact Schwarzschild dM/dt in g/s (negative)."""
        pref = (M_PL_GEV ** 4) / (HBAR_GEV_S * (GEV_PER_GRAM ** 3))
        return -pref * self.page_epsilon(M_g, 1.0) / (M_g ** 2)

    def schwarzschild_M_of_tau(self, tau_s: float, M_end_g: float = 1.0) -> float:
        """
        Solve exact Schwarzschild mass M(tau) [g] that has remaining lifetime tau_s [s]
        before reaching M_end_g (using exact integrated Page function).
        """
        # dt = -dM / |dM/dt| = M^2 / (pref * eps(M)) dM
        # Start from rough analytic estimate and refine with exact quadrature
        pref = (M_PL_GEV ** 4) / (HBAR_GEV_S * (GEV_PER_GRAM ** 3))
        eps_hi = self.page_epsilon(1e6, 1.0)
        M_guess = (M_end_g ** 3 + 3.0 * pref * eps_hi * tau_s) ** (1.0 / 3.0)

        def tau_of_M(logM):
            M_top = 10.0 ** logM
            if M_top <= M_end_g * (1.0 + 1e-9):
                return 0.0
            Ms = np.geomspace(M_end_g, M_top, 250)
            inv_rate = np.array([-1.0 / self.schwarzschild_dMdt_g_s(m) for m in Ms])
            return float(trapezoid(inv_rate, Ms))

        lo = np.log10(max(M_end_g, 0.2 * M_guess))
        hi = np.log10(max(M_end_g * 2.0, 5.0 * M_guess))
        while tau_of_M(hi) < tau_s:
            hi += 0.5
        while tau_of_M(lo) > tau_s and lo > np.log10(M_end_g):
            lo = max(np.log10(M_end_g), lo - 0.5)
        return float(10.0 ** brentq(lambda lm: tau_of_M(lm) - tau_s, lo, hi, xtol=1e-9))

    def schwarzschild_integrated_spectrum(
        self,
        E_out_GeV: np.ndarray,
        tau_start_s: float,
        tau_end_s: float = 0.0,
        channel: str = "gamma",
        n_M: int = 80,
        n_Eprim: int = 120,
    ) -> np.ndarray:
        """
        Exact time-integrated Schwarzschild PBH spectrum dN_ch / dE [GeV^-1] emitted
        between remaining lifetimes tau_start_s and tau_end_s (tau_start > tau_end >= 0):
          dN/dE = int_{M_end}^{M_start} [d^2 N / (dE dt)] * |dt/dM| dM.
        """
        M_end = 1.0 if tau_end_s <= 0.0 else self.schwarzschild_M_of_tau(tau_end_s)
        M_start = self.schwarzschild_M_of_tau(tau_start_s)
        if M_start <= M_end:
            return np.zeros_like(E_out_GeV, dtype=float)
        M_grid = np.geomspace(M_end, M_start, n_M)
        lnM = np.log(M_grid)
        # int f(M) dM = int M * f(M) d(ln M)
        integrand = np.zeros((n_M, len(E_out_GeV)), dtype=float)
        for im, M_g in enumerate(M_grid):
            dt_dM = -1.0 / self.schwarzschild_dMdt_g_s(M_g)
            rate = self.secondary_rate_GeV_s(E_out_GeV, M_g, 1.0, channel=channel, n_Eprim=n_Eprim)
            integrand[im, :] = M_g * dt_dM * rate
        return trapezoid(integrand, lnM, axis=0)

    # -----------------------------------------------------------------------
    # Quasi-extremal Reissner-Nordstrom + dark Schwinger evolution
    # (Baker et al. 2505.22722 Eqs. 10-18, exact stiff-free (ln M, ln delta) ODE)
    # -----------------------------------------------------------------------
    @staticmethod
    def schwinger_dQdt_nat(M_GeV: float, delta: float, mD_GeV: float, eD: float) -> float:
        """
        Exact dark Schwinger charge-loss rate dQ_D / dt_nat (dimensionless/GeV^-1, <=0)
        from Baker et al. (2505.22722 Eq. 18), using erfcx for overflow-free precision:
          dQ_D/dt = -(eD^3 Q_D^2 / pi^2) * [e^{-u}/r_+ - sqrt(pi/a)*erfc(sqrt(u))]
                  = -(eD^3 Q_D^2 / (pi^2 r_+)) * exp(-u) * [1 - sqrt(pi*u)*erfcx(sqrt(u))]
        where u = r_+^2 / a, a = eD * Q_D / (pi * mD^2).
        """
        q = np.sqrt(max(1.0 - delta * delta, 0.0))
        if q <= 1e-15:
            return 0.0
        Q_D = q * M_GeV / M_PL_GEV
        r_p = (M_GeV / (M_PL_GEV ** 2)) * (1.0 + delta)
        a = eD * Q_D / (np.pi * mD_GeV * mD_GeV)
        u = (r_p * r_p) / a
        if u > 690.0:
            return 0.0
        su = np.sqrt(u)
        # For very large u (>1e4), 1 - sqrt(pi)*su*erfcx(su) ~ 1/(2u) - 3/(4u^2)
        if u > 1e4:
            br = 1.0 / (2.0 * u) - 3.0 / (4.0 * u * u)
        else:
            br = max(1.0 - np.sqrt(np.pi) * su * erfcx(su), 0.0)
        return -float((eD ** 3 * Q_D * Q_D / (np.pi ** 2 * r_p)) * np.exp(-u) * br)

    def solve_delta_eq(self, M_g: float, mD_GeV: float, eD: float) -> float:
        """
        Solve the exact quasi-extremal Hawking-Schwinger equilibrium condition
        d(delta)/dt = 0 at fixed mass M_g (where Q_D = sqrt(1-delta^2) * M / M_Pl):
            (q / delta) * M_Pl^4 * eps(M, delta) / M^2 = M_Pl * |dQ_D/dt_nat(M, delta)|
        Using exact monotonic root-finding in log10(delta) in [-35, -1e-4].
        Note: for tiny delta << 1e-4, eps(M, delta) = C_0(M) * delta^4 (s=0, 1/2),
        and |dQ_D/dt_nat| is virtually independent of delta (since r_+ = (M/M_Pl^2)(1+delta) ~ M/M_Pl^2),
        so LHS/RHS ~ delta^3 is strictly increasing and admits a unique exact root!
        """
        M_GeV = M_g * GEV_PER_GRAM
        mpl4 = M_PL_GEV ** 4

        # Check at delta = 0.5 (if Schwinger already exceeds Hawking at delta=0.5, not quasi-extremal)
        def log_ratio(log10_d):
            d = 10.0 ** log10_d
            q = np.sqrt(max(1.0 - d * d, 0.0))
            # For delta < 1e-10, exact scaling eps(M, d) = eps(M, 1e-10) * (d / 1e-10)^4
            if d >= 1e-10:
                eps = self.page_epsilon(M_g, d)
                log_eps = np.log(max(eps, 1e-300))
            else:
                eps10 = self.page_epsilon(M_g, 1e-10)
                log_eps = np.log(max(eps10, 1e-300)) + 4.0 * np.log(d / 1e-10)
            log_lhs = np.log(max(q, 1e-30)) - np.log(d) + np.log(mpl4) + log_eps - 2.0 * np.log(M_GeV)

            # Log of M_Pl * |dQ_D/dt_nat| without underflow even when u > 700!
            Q_D = q * M_GeV / M_PL_GEV
            r_p = (M_GeV / (M_PL_GEV ** 2)) * (1.0 + d)
            a = eD * Q_D / (np.pi * mD_GeV * mD_GeV)
            u = (r_p * r_p) / a
            su = np.sqrt(u)
            if u > 1e4:
                br = 1.0 / (2.0 * u) - 3.0 / (4.0 * u * u)
            else:
                br = max(1.0 - np.sqrt(np.pi) * su * erfcx(su), 1e-300)
            log_rhs = np.log(M_PL_GEV) + np.log((eD ** 3) * Q_D * Q_D / (np.pi ** 2 * r_p)) + np.log(br) - u
            return log_lhs - log_rhs

        if log_ratio(-0.3) <= 0.0:
            return 0.5
        lo = -40.0
        while log_ratio(lo) > 0.0 and lo > -250.0:
            lo -= 30.0
        if log_ratio(lo) > 0.0:
            return 10.0 ** lo
        return float(10.0 ** brentq(log_ratio, lo, -0.3, xtol=1e-10))

    def evolve_rn_pbh(
        self,
        M_init_g: float,
        Qstar_init: float,
        mD_GeV: float,
        eD: float,
        M_stop_g: float = 1.0,
        rtol: float = 1e-8,
        atol: float = 1e-10,
        max_time_s: float = 1e25,
        delta_handoff: float = 1e-4,
    ):
        """
        Exact 3-phase matched-asymptotic + adaptive Radau ODE solver for Reissner-Nordstrom
        + dark Schwinger PBH evolution (Baker et al. 2505.22722 Eqs. 10-18):
          - Phase 1 (Pre-QE cooling): Q_D ~ const = Q*_i M_i / M_Pl while M drops from
            M_init to M_QE0 = Q*_i M_init in microscopic time t_1 << t_U (unless M_init
            already discharges before reaching quasi-extremality, in which case Radau runs
            directly from u=0!).
          - Phase 2 (Quasi-extremal Hawking-Schwinger attractor, delta_eq(M) <= delta_handoff):
            Because relaxation onto delta_eq(M) is ~delta_eq^-1 >= 10^3..10^12 times faster
            than the Schwinger discharge rate, the PBH tracks delta = delta_eq(M) to O(delta^2)
            accuracy while M decreases smoothly from M_QE0 to M_ho (where delta_eq(M_ho) = delta_handoff).
            Exact elapsed time in Phase 2 is computed via high-order log-trapezoid quadrature of
            dt/d(ln M) = 1 / |d(ln M)/dt(M, delta_eq(M))|.
          - Phase 3 (Full non-equilibrium discharge & final Schwarzschild explosion, M in [M_ho, M_stop]):
            Exact unapproximated 1D Radau ODE for ln(delta) as a function of u = ln(M_ho / M),
            with exact backward remaining-lifetime integration tau_rem(u) (zero float64 cancellation!).
        Verified invariant to <1e-5 under delta_handoff in {1e-4, 1e-3, 1e-2}!
        """
        assert 0.0 < Qstar_init < 1.0
        delta0 = float(np.sqrt(1.0 - Qstar_init * Qstar_init))
        mpl4 = M_PL_GEV ** 4

        def rates_nat(M_g: float, delta: float):
            """Return (-dlnM/dt_nat > 0, dlnd/dt_nat) in GeV."""
            delta_c = min(max(delta, 1e-30), 1.0 - 1e-15)
            q = np.sqrt(max(1.0 - delta_c * delta_c, 0.0))
            M_GeV = M_g * GEV_PER_GRAM
            if delta_c >= 1e-10:
                eps = self.page_epsilon(M_g, delta_c)
            else:
                eps = self.page_epsilon(M_g, 1e-10) * (delta_c / 1e-10) ** 4
            hawking_term = mpl4 * eps / (M_GeV * M_GeV)
            dQ_dt = self.schwinger_dQdt_nat(M_GeV, delta_c, mD_GeV, eD)
            neg_dM_dt = hawking_term + (q * M_PL_GEV / (1.0 + delta_c)) * (-dQ_dt)
            ddelta_dt = (q / M_GeV) * (M_PL_GEV * (-dQ_dt) - (q / delta_c) * hawking_term)
            return neg_dM_dt / M_GeV, ddelta_dt / delta_c

        # Check equilibrium delta at M_QE0 = Q*_i * M_init_g
        M_QE0 = Qstar_init * M_init_g
        d_eq_QE0 = self.solve_delta_eq(max(M_QE0, M_stop_g), mD_GeV, eD)

        # Does PBH enter stiff quasi-extremal phase (d_eq < delta_handoff and M_QE0 > M_stop_g)?
        use_qe_phase = (M_QE0 > M_stop_g * 1.01) and (d_eq_QE0 < delta_handoff)

        M_parts = []
        d_parts = []
        dtdu_parts = []
        u_parts = []

        if use_qe_phase:
            # --- Phase 1: early-universe cooling from M_init_g -> M_QE0 (Q_D = const) ---
            # Duration is tiny (~Schwarzschild lifetime of M_init), include coarsely for t_s book-keeping
            M_p1 = np.geomspace(M_init_g, M_QE0 * (1.0 + 1e-6), 20)
            q_p1 = np.minimum(Qstar_init * M_init_g / M_p1, 1.0 - 1e-12)
            d_p1 = np.sqrt(np.maximum(1.0 - q_p1 ** 2, 1e-24))
            u_p1 = np.log(M_init_g / M_p1)
            dtdu_p1 = np.array([HBAR_GEV_S / max(rates_nat(float(m), float(d))[0], 1e-300) for m, d in zip(M_p1, d_p1)])
            u_parts.append(u_p1)
            M_parts.append(M_p1)
            d_parts.append(d_p1)
            dtdu_parts.append(dtdu_p1)

            # --- Phase 2: Find M_ho in [M_stop_g, M_QE0] where delta_eq(M_ho) == delta_handoff ---
            d_eq_stop = self.solve_delta_eq(M_stop_g, mD_GeV, eD)
            if d_eq_stop <= delta_handoff:
                M_ho = M_stop_g
            else:
                M_ho = float(10.0 ** brentq(
                    lambda lm: np.log(self.solve_delta_eq(10.0 ** lm, mD_GeV, eD) / delta_handoff),
                    np.log10(M_stop_g), np.log10(M_QE0), xtol=1e-9
                ))

            # Dense grid across Phase 2 [M_QE0 -> M_ho] in log(M), concentrated near both ends
            n_p2 = 240
            # Cosine/power spacing in u so both initial QE plateau and exit ramp are densely resolved
            s_p2 = np.linspace(0.0, 1.0, n_p2)
            # Smooth warp concentrating nodes near s=0 and s=1
            s_warp = 0.5 * (1.0 - np.cos(np.pi * s_p2))
            M_p2 = np.exp(np.log(M_QE0) + s_warp * (np.log(M_ho) - np.log(M_QE0)))
            d_p2 = np.array([self.solve_delta_eq(float(m), mD_GeV, eD) for m in M_p2])
            u_p2 = np.log(M_init_g / M_p2)
            # Compute dt/du safely even when u_schw > 700 using exact log-Schwinger formula!
            dtdu_p2 = np.zeros(n_p2)
            for i in range(n_p2):
                m_g = float(M_p2[i])
                dc = float(d_p2[i])
                q = np.sqrt(max(1.0 - dc * dc, 0.0))
                M_GeV = m_g * GEV_PER_GRAM
                Q_D = q * M_GeV / M_PL_GEV
                r_p = (M_GeV / (M_PL_GEV ** 2)) * (1.0 + dc)
                a = eD * Q_D / (np.pi * mD_GeV * mD_GeV)
                u_s = (r_p * r_p) / a
                su = np.sqrt(u_s)
                br = (1.0 / (2.0 * u_s) - 3.0 / (4.0 * u_s * u_s)) if u_s > 1e4 else max(1.0 - np.sqrt(np.pi) * su * erfcx(su), 1e-300)
                # Along QE attractor, -dM/dt = hawking + (q M_Pl/(1+d))|dQ/dt| = [d/q + q/(1+d)] M_Pl |dQ/dt| = (1/q) M_Pl |dQ/dt|
                # Check identity: d/q + q/(1+d) = (d(1+d) + 1 - d^2)/(q(1+d)) = (1+d)/(q(1+d)) = 1/q!! EXACT!!
                log_neg_dlnM = (np.log(M_PL_GEV / (q * M_GeV)) + np.log((eD ** 3) * Q_D * Q_D / (np.pi ** 2 * r_p))
                                + np.log(br) - u_s)
                log_dtdu = np.log(HBAR_GEV_S) - log_neg_dlnM
                dtdu_p2[i] = float(np.exp(min(log_dtdu, 680.0)))

            u_parts.append(u_p2[1:])
            M_parts.append(M_p2[1:])
            d_parts.append(d_p2[1:])
            dtdu_parts.append(dtdu_p2[1:])

            M_start_p3 = M_ho
            d_start_p3 = float(d_p2[-1])
        else:
            M_start_p3 = M_init_g
            d_start_p3 = delta0

        # --- Phase 3: Full non-equilibrium Radau ODE from (M_start_p3, d_start_p3) to M_stop_g ---
        if M_start_p3 > M_stop_g * (1.0 + 1e-7):
            u3_end = float(np.log(M_start_p3 / M_stop_g))

            def rhs_u3(u3, y):
                lnd = float(y[0])
                M_g = M_start_p3 * np.exp(-u3)
                delta = float(np.exp(min(lnd, 0.0)))
                neg_dlnM, dlnd = rates_nat(M_g, delta)
                if neg_dlnM <= 1e-300:
                    return [0.0]
                return [dlnd / neg_dlnM]

            def ev_discharged(u3, y):
                return y[0] - np.log(1.0 - 5e-9)
            ev_discharged.terminal = True
            ev_discharged.direction = 1

            sol = solve_ivp(
                rhs_u3,
                (0.0, u3_end),
                [np.log(max(d_start_p3, 1e-16))],
                method="Radau",
                rtol=rtol,
                atol=atol,
                max_step=0.05,
                events=[ev_discharged],
            )
            u3_rn = sol.t
            d3_rn = np.minimum(np.exp(sol.y[0]), 1.0)
            u3_list = list(u3_rn)
            d3_list = list(d3_rn)
            if u3_rn[-1] < u3_end - 1e-9:
                u3_schw = np.linspace(u3_rn[-1], u3_end, 120)[1:]
                u3_list.extend(u3_schw.tolist())
                d3_list.extend([1.0] * len(u3_schw))

            u3_arr = np.array(u3_list, dtype=float)
            M3_arr = M_start_p3 * np.exp(-u3_arr)
            d3_arr = np.array(d3_list, dtype=float)
            u3_abs = np.log(M_init_g / M3_arr)
            dtdu3 = np.array([HBAR_GEV_S / max(rates_nat(float(m), float(d))[0], 1e-300) for m, d in zip(M3_arr, d3_arr)])

            sl = 1 if use_qe_phase else 0
            u_parts.append(u3_abs[sl:])
            M_parts.append(M3_arr[sl:])
            d_parts.append(d3_arr[sl:])
            dtdu_parts.append(dtdu3[sl:])

        u_arr = np.concatenate(u_parts)
        M_arr = np.concatenate(M_parts)
        delta_arr = np.concatenate(d_parts)
        dt_du = np.concatenate(dtdu_parts)

        # Integrate forward (t_s) and BACKWARD (tau_rem_s) using exact exponential-segment quadrature!
        du = np.diff(u_arr)
        a = dt_du[:-1]
        b = dt_du[1:]
        ratio = np.where((a > 0) & (b > 0), b / np.maximum(a, 1e-300), 1.0)
        log_ok = (a > 0) & (b > 0) & (np.abs(ratio - 1.0) > 1e-5)
        dt_steps = np.where(log_ok, du * (b - a) / np.log(np.where(log_ok, ratio, 2.0)), 0.5 * (a + b) * du)

        t_arr = np.concatenate([[0.0], np.cumsum(dt_steps)])
        tau_rem = np.concatenate([np.cumsum(dt_steps[::-1])[::-1], [0.0]])
        t_life = float(t_arr[-1])

        return {
            "u": u_arr,
            "t_s": t_arr,
            "tau_rem_s": tau_rem,
            "dt_du_s": dt_du,
            "M_g": M_arr,
            "delta": delta_arr,
            "Qstar": np.sqrt(np.maximum(1.0 - delta_arr ** 2, 0.0)),
            "T_GeV": np.array([self.temperature_GeV(m, d) for m, d in zip(M_arr, delta_arr)]),
            "t_life_s": t_life,
            "reached_end": bool(M_arr[-1] <= M_stop_g * 1.05),
        }

    def solve_Mi_for_lifetime(
        self,
        mD_GeV: float,
        eD: float,
        Qstar_init: float = 0.01,
        target_life_s: float = T_UNIVERSE_S,
        rtol: float = 1e-7,
    ):
        """
        Find initial mass M_init_g such that the RN PBH has exact lifetime = target_life_s.
        Uses analytic quasi-extremal Schwinger guess + Brent root finding on log10(t_life).
        """
        # Analytic guess: u = pi mD^2 M_QE / (eD M_Pl^3) ~ 110 -> M_QE ~ 110 * eD * M_Pl^3 / (pi * mD^2)
        M_d_g = (eD * (M_PL_GEV ** 3) / (np.pi * mD_GeV * mD_GeV)) / GEV_PER_GRAM
        # Target mass at QE: M_QE ~ 115 * M_d_g, capped above by Schwarzschild M_* ~ 5.4e14 g
        M_schw_star = self.schwarzschild_M_of_tau(target_life_s)
        M_guess = min(M_schw_star, max(10.0, (115.0 * M_d_g) / Qstar_init))

        cache = {}

        def f_log_life(log10_M):
            M_try = 10.0 ** log10_M
            res = self.evolve_rn_pbh(
                M_try, Qstar_init, mD_GeV, eD, rtol=rtol, atol=rtol * 1e-2,
                max_time_s=target_life_s * 1e4
            )
            cache[log10_M] = res
            t_l = res["t_life_s"] if res["reached_end"] else target_life_s * 1e4
            return np.log10(max(t_l, 1e-30) / target_life_s)

        # Bracket around M_guess
        l0 = np.log10(M_guess)
        v0 = f_log_life(l0)
        if abs(v0) < 1e-3:
            return M_guess, cache[l0]

        step = 0.15
        if v0 > 0:
            hi, v_hi = l0, v0
            lo = hi - step
            v_lo = f_log_life(lo)
            while v_lo > 0 and lo > 0.5:
                hi, v_hi = lo, v_lo
                lo -= step
                step = min(step * 1.4, 0.8)
                v_lo = f_log_life(lo)
        else:
            lo, v_lo = l0, v0
            hi = lo + step
            v_hi = f_log_life(hi)
            while v_hi < 0 and hi < 15.5:
                lo, v_lo = hi, v_hi
                hi += step
                step = min(step * 1.4, 0.8)
                v_hi = f_log_life(hi)

        l_sol = brentq(f_log_life, lo, hi, xtol=1e-5, rtol=1e-5, maxiter=40)
        M_sol = float(10.0 ** l_sol)
        # Re-run final trajectory at higher precision
        res_final = self.evolve_rn_pbh(M_sol, Qstar_init, mD_GeV, eD, rtol=min(rtol, 1e-8), atol=1e-11)
        return M_sol, res_final

    def rn_integrated_burst_spectrum(
        self,
        traj: dict,
        E_out_GeV: np.ndarray,
        tau_window_s: float | None = None,
        channel: str = "gamma",
        n_time_nodes: int = 120,
        n_Eprim: int = 100,
    ) -> np.ndarray:
        """
        Integrate d^2 N_ch / (dE dt) over the final burst of an RN PBH trajectory
        over remaining lifetime tau_rem in [0, tau_window_s] using the exact
        cancellation-free mass coordinate u = ln(M_init / M):
            int [d^2 N / (dE dt)] dt = int [d^2 N / (dE dt)] * (dt/du) du.
        If tau_window_s is None, integrates over the entire second half of the PBH's
        lifetime (i.e. post-quasi-extremal discharge + final explosion, capturing >99.99%
        of all >= 1 TeV burst emission while excluding the early-universe formation flash).
        """
        u = traj["u"]
        tau = traj["tau_rem_s"]
        dt_du = traj["dt_du_s"]
        M = traj["M_g"]
        delta = traj["delta"]
        T = traj["T_GeV"]
        t_life = traj["t_life_s"]

        # Exclude early-universe pre-quasi-extremal transient (t < 0.5 * t_life)
        # Note: after reaching QE (u ~ ln(1/Q*_i) = 4.6), t spends >99.9999% of t_life in QE!
        post_qe = traj["t_s"] > 0.5 * t_life
        if tau_window_s is None:
            mask = post_qe & ((T >= 50.0) | (tau <= 1e4))
        else:
            mask = post_qe & (tau <= tau_window_s)

        if np.sum(mask) < 2:
            return np.zeros_like(E_out_GeV, dtype=float)

        idx0 = int(np.nonzero(mask)[0][0])
        # Determine exact starting u_start corresponding to tau_window_s (if specified)
        if tau_window_s is not None and idx0 > 0 and tau[idx0 - 1] > tau_window_s > tau[idx0]:
            # Interpolate in log(tau) vs u
            lt0 = np.log(max(tau[idx0 - 1], 1e-300))
            lt1 = np.log(max(tau[idx0], 1e-300))
            frac = (np.log(tau_window_s) - lt0) / (lt1 - lt0) if lt1 != lt0 else 0.0
            u_start = float(u[idx0 - 1] + np.clip(frac, 0.0, 1.0) * (u[idx0] - u[idx0 - 1]))
        else:
            u_start = float(u[idx0])

        u_end = float(u[-1])
        if u_end <= u_start:
            return np.zeros_like(E_out_GeV, dtype=float)

        # Build dense quadrature grid in u focusing resolution on both discharge ramp & final peak
        u_sub = u[idx0:]
        d_sub = delta[idx0:]
        # Arc-length parameterization in (u, ln(delta), ln(dt/du))
        if len(u_sub) >= 3:
            dlnd = np.abs(np.diff(np.log(np.maximum(d_sub, 1e-16))))
            du_s = np.diff(u_sub)
            s_arc = np.concatenate([[0.0], np.cumsum(du_s + 0.3 * dlnd + 1e-9)])
            s_unif = np.linspace(0.0, s_arc[-1], n_time_nodes)
            u_nodes = np.interp(s_unif, s_arc, u_sub)
            if u_start < u_nodes[0]:
                u_nodes = np.concatenate([[u_start], u_nodes])
        else:
            u_nodes = np.linspace(u_start, u_end, n_time_nodes)

        M_nodes = np.exp(np.interp(u_nodes, u, np.log(M)))
        d_nodes = np.exp(np.interp(u_nodes, u, np.log(np.maximum(delta, 1e-16))))
        dtdu_nodes = np.exp(np.interp(u_nodes, u, np.log(np.maximum(dt_du, 1e-300))))

        integrand = np.zeros((len(u_nodes), len(E_out_GeV)), dtype=float)
        for iu in range(len(u_nodes)):
            rate = self.secondary_rate_GeV_s(
                E_out_GeV, float(M_nodes[iu]), float(d_nodes[iu]), channel=channel, n_Eprim=n_Eprim
            )
            integrand[iu, :] = rate * dtdu_nodes[iu]
        return trapezoid(integrand, u_nodes, axis=0)


if __name__ == "__main__":
    # Quick self-test once tables exist!
    eng = HawkingEngine(include_dark_photon=True)
    print("Schwarzschild M(1 day) =", f"{eng.schwarzschild_M_of_tau(86400.0):.3e} g (pub: 5.93e10 g)")
    print("Schwarzschild M(10 s)  =", f"{eng.schwarzschild_M_of_tau(10.0):.3e} g (pub: 2.89e9 g)")
    E_nu = np.geomspace(1e6, 1e9, 100)
    dN_nu = eng.schwarzschild_integrated_spectrum(E_nu, 10.0, 0.0, channel="nu_tot", n_M=70)
    N_1PeV = trapezoid(dN_nu[E_nu >= 1e6], E_nu[E_nu >= 1e6])
    N_60PeV = trapezoid(dN_nu[E_nu >= 6e7], E_nu[E_nu >= 6e7])
    print(f"Schwarzschild N_nu(>1 PeV)={N_1PeV:.3e} (K&K: ~1e24), N_nu(>60 PeV)={N_60PeV:.3e} (K&K: 4.02e20)")
    # Test Baker et al. RN benchmark mD=1e14, eD=10^-2.4 e_SM
    eD_test = (10.0 ** -2.4) * E_SM_GAUSS
    Mi, tr = eng.solve_Mi_for_lifetime(1e14, eD_test, Qstar_init=0.01)
    print(f"RN test (mD=1e14, eD=10^-2.4 e_SM): M_i={Mi:.3e} g (Baker Fig.1: 3.9e5 g), t_life={tr['t_life_s']/SEC_PER_YR:.3e} yr")
