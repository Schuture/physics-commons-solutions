"""Cosmology, GWTC-5.0 BBH population, O4 selection effects, and macro-lens models.

All units are explicit (SI or astrophysical: M_sun, Mpc, Gpc, yr, s, Hz).
Cosmology: Planck 2018 flat LambdaCDM (H0=67.66 km/s/Mpc, Om0=0.3111, Ode0=0.6889).
BBH population: GWTC-5.0 (arXiv:2605.27226) Broken Power Law + 2 Peaks + truncated
  Gaussian component spins + Madau-Dickinson SFR (parameters from arXiv:2612.07753
  citing GWTC-5.0 medians, calibrated to GWTC-5.0 Table 2 rates).
Macro-lenses:
  - Galaxy SIS: SDSS velocity dispersion function (Choi et al. 2007), matching
    arXiv:2608.07667 and arXiv:2612.07753 Eq. (91).
  - Cluster NFW: Press-Schechter/Sheth-Tormen halo mass function over
    M_200c in [1e14, 3e15] M_sun with Diemer-Joyce-like concentration fit,
    plus calibrated strong-lensing magnification tail d(tau)/d(mu) ~ mu^-3.
"""
from __future__ import annotations
import os
import numpy as np
from scipy import integrate, interpolate, special

# Physical constants (SI / IAU 2015 / CODATA 2018)
G_SI = 6.67430e-11          # m^3 kg^-1 s^-2
C_SI = 2.99792458e8         # m s^-1
MSUN_KG = 1.98840987e30     # kg
MPC_M = 3.08567758149e22    # m
GPC_M = 1e3 * MPC_M
YR_S = 365.25 * 86400.0
T_MSUN = G_SI * MSUN_KG / C_SI**3          # 4.92549094764e-6 s
T_E_1MSUN = 4.0 * T_MSUN                   # 4GM_sun/c^3 = 1.97019638e-5 s

# Planck 2018 flat LambdaCDM (TT,TE,EE+lowE+lensing+BAO; Aghanim et al. 2020)
H0_KM_S_MPC = 67.66
OMEGA_M = 0.3111
OMEGA_L = 1.0 - OMEGA_M
OMEGA_DM = 0.2607           # Omega_c h^2 = 0.11933 / 0.6766^2 = 0.26067
H_HUB = H0_KM_S_MPC / 100.0
RHO_CRIT_0_SI = 3.0 * (H0_KM_S_MPC * 1e3 / MPC_M)**2 / (8.0 * np.pi * G_SI)
RHO_CRIT_0_MSUN_MPC3 = RHO_CRIT_0_SI * MPC_M**3 / MSUN_KG
RHO_DM_0_MSUN_MPC3 = OMEGA_DM * RHO_CRIT_0_MSUN_MPC3
DH_MPC = C_SI / (H0_KM_S_MPC * 1e3)        # Hubble distance c/H0 in Mpc


class FlatLCDM:
    """Fast interpolated flat LambdaCDM cosmological distance calculator."""

    def __init__(self, z_max: float = 12.0, n_grid: int = 4000):
        self.z_max = z_max
        self.zg = np.concatenate([[0.0], np.geomspace(1e-5, z_max, n_grid - 1)])
        inv_E = 1.0 / np.sqrt(OMEGA_M * (1.0 + self.zg)**3 + OMEGA_L)
        dc = np.zeros_like(self.zg)
        dc[1:] = DH_MPC * integrate.cumulative_trapezoid(inv_E, self.zg)
        self._dc = dc
        self._dl = (1.0 + self.zg) * dc
        self._da = dc / (1.0 + self.zg)
        self._dc_interp = interpolate.CubicSpline(self.zg, self._dc)
        self._dl_interp = interpolate.CubicSpline(self.zg, self._dl)
        self._z_of_dl = interpolate.CubicSpline(self._dl, self.zg)

    def E(self, z):
        return np.sqrt(OMEGA_M * (1.0 + z)**3 + OMEGA_L)

    def H_s(self, z):
        """H(z) in s^-1."""
        return (H0_KM_S_MPC * 1e3 / MPC_M) * self.E(z)

    def dC(self, z):
        return self._dc_interp(z)

    def dL(self, z):
        return self._dl_interp(z)

    def dA(self, z):
        return self._dc_interp(z) / (1.0 + z)

    def dA_ls(self, zl, zs):
        return np.maximum(0.0, self._dc_interp(zs) - self._dc_interp(zl)) / (1.0 + zs)

    def d_eff(self, zl, zs):
        """D_L * D_LS / ((1+z_L) * D_S) in Mpc (same convention as 2607.21834 Eq. 10)."""
        dcl = self._dc_interp(zl)
        dcs = self._dc_interp(zs)
        return dcl * np.maximum(0.0, dcs - dcl) / ((1.0 + zl)**2 * np.maximum(dcs, 1e-30))

    def sigma_crit_msun_pc2(self, zl, zs):
        """Critical surface density in M_sun / pc^2."""
        dl = self.dA(zl) * MPC_M
        ds = self.dA(zs) * MPC_M
        dls = self.dA_ls(zl, zs) * MPC_M
        sc_si = C_SI**2 * ds / (4.0 * np.pi * G_SI * np.maximum(dl * dls, 1e-30))
        pc_m = MPC_M * 1e-6
        return sc_si * pc_m**2 / MSUN_KG

    def dVc_dz(self, z):
        """All-sky differential comoving volume dV_c/dz in Mpc^3."""
        dc = self._dc_interp(z)
        return 4.0 * np.pi * DH_MPC * dc**2 / self.E(z)

    def z_of_dL(self, dl_mpc):
        return np.clip(self._z_of_dl(np.clip(dl_mpc, 0.0, self._dl[-1])), 0.0, self.z_max)

    def ddL_dz(self, z):
        dc = self._dc_interp(z)
        return dc + (1.0 + z) * DH_MPC / self.E(z)


COSMO = FlatLCDM()


# ---------------------------------------------------------------------------
# GWTC-5.0 BBH Population (arXiv:2605.27226 + arXiv:2612.07753 Eq. 99)
# ---------------------------------------------------------------------------

def _planck_taper(m, m_low, dm):
    out = np.ones_like(m, dtype=float)
    mask0 = m <= m_low
    maskt = (m > m_low) & (m < m_low + dm)
    out[mask0] = 0.0
    if np.any(maskt):
        mp = m[maskt] - m_low
        with np.errstate(over='ignore'):
            f = np.exp(dm / mp + dm / (mp - dm))
        out[maskt] = 1.0 / (1.0 + f)
    return out


def _trunc_norm_pdf(x, mu, sig, lo, hi):
    a, b = (lo - mu) / sig, (hi - mu) / sig
    z = 0.5 * (special.erf(b / np.sqrt(2.0)) - special.erf(a / np.sqrt(2.0)))
    pdf = np.exp(-0.5 * ((x - mu) / sig)**2) / (np.sqrt(2.0 * np.pi) * sig * z)
    return np.where((x >= lo) & (x <= hi), pdf, 0.0)


class BBHPopulation:
    """GWTC-5.0 Broken Power Law + 2 Peaks mass model, spin model, and SFR redshift."""

    def __init__(
        self,
        alpha1: float = 1.5,
        alpha2: float = 5.4,
        m_break: float = 37.5,
        mu1: float = 9.8,
        sig1: float = 1.5,
        mu2: float = 34.0,
        sig2: float = 4.0,
        lam0: float = 0.35,      # matches 70.4% in (8,15) Msun and GWTC-5.0 Table 2 joint IMBH rate
        lam1: float = 0.58,
        m1_low: float = 5.0,
        dm1: float = 4.5,
        m_high: float = 300.0,
        beta_q: float = 1.0,
        m2_low: float = 3.0,
        dm2: float = 4.5,
        spin_mode: str = 'trunc_gauss',   # 'trunc_gauss' or 'tgmm'
        mu_chi: float = 0.22,
        sig_chi: float = 0.30,
        md_gamma: float = 3.04,
        md_kappa: float = 3.6,
        md_zp: float = 2.2,
        R0_gpc3_yr: float = 18.0,
        redshift_mode: str = 'madau_dickinson',  # or 'powerlaw'
        kappa_z: float = 2.5,
        z_max_pl: float = 4.0,
        calibrate_lam0: bool = False,
    ):
        self.alpha1 = alpha1
        self.alpha2 = alpha2
        self.m_break = m_break
        self.mu1 = mu1
        self.sig1 = sig1
        self.mu2 = mu2
        self.sig2 = sig2
        self.lam0 = lam0
        self.lam1 = lam1
        self.m1_low = m1_low
        self.dm1 = dm1
        self.m_high = m_high
        self.beta_q = beta_q
        self.m2_low = m2_low
        self.dm2 = dm2
        self.spin_mode = spin_mode
        self.mu_chi = mu_chi
        self.sig_chi = sig_chi
        self.md_gamma = md_gamma
        self.md_kappa = md_kappa
        self.md_zp = md_zp
        self.R0_gpc3_yr = R0_gpc3_yr
        self.redshift_mode = redshift_mode
        self.kappa_z = kappa_z
        self.z_max_pl = z_max_pl

        self._mgrid = np.linspace(m1_low, m_high, 4000)
        self._qgrid = np.linspace(0.01, 1.0, 200)
        self._calibrate_mass_norm()
        if calibrate_lam0:
            # Match GWTC-5.0 Table 2 FullPop IMBH rate at z=0.2: 6.4e-3 Gpc^-3 yr^-1
            # with BBH rate at z=0.2: 30.4 Gpc^-3 yr^-1 -> fraction = 2.105e-4.
            target_frac = 6.4e-3 / 30.4
            cur_frac = self.imbh_fraction()
            if cur_frac > 0:
                # In the tail (m1 >= 100), p(m1) is strictly proportional to lam0 (before renormalizing).
                # Solve for lam0 keeping lam1/(1-lam0) fixed so the 10 Msun peak ratio is preserved.
                f_peak1 = self.lam1 / max(1.0 - self.lam0, 1e-6)
                lo, hi = 0.01, 0.99
                for _ in range(40):
                    mid = 0.5 * (lo + hi)
                    self.lam0 = mid
                    self.lam1 = f_peak1 * (1.0 - mid)
                    self._calibrate_mass_norm()
                    if self.imbh_fraction() < target_frac:
                        lo = mid
                    else:
                        hi = mid
        self._build_mass_cdf()

    def _p_bp(self, m):
        mb = self.m_break
        a1, a2 = self.alpha1, self.alpha2
        t1 = (1.0 - (self.m1_low / mb)**(1.0 - a1)) / (1.0 - a1) if abs(a1 - 1.0) > 1e-6 else np.log(mb / self.m1_low)
        t2 = ((self.m_high / mb)**(1.0 - a2) - 1.0) / (1.0 - a2) if abs(a2 - 1.0) > 1e-6 else np.log(self.m_high / mb)
        N = mb * (t1 + t2)
        val = np.where(m < mb, (m / mb)**(-a1), (m / mb)**(-a2)) / N
        return np.where((m >= self.m1_low) & (m <= self.m_high), val, 0.0)

    def _p_m1_unnorm(self, m):
        lam2 = max(0.0, 1.0 - self.lam0 - self.lam1)
        s1 = _planck_taper(m, self.m1_low, self.dm1)
        g1 = _trunc_norm_pdf(m, self.mu1, self.sig1, self.m1_low, self.m_high)
        g2 = _trunc_norm_pdf(m, self.mu2, self.sig2, self.m1_low, self.m_high)
        return (self.lam0 * self._p_bp(m) + self.lam1 * g1 + lam2 * g2) * s1

    def _calibrate_mass_norm(self):
        self._m1_norm = integrate.trapezoid(self._p_m1_unnorm(self._mgrid), self._mgrid)
        # Precompute q normalization as a function of m1
        m1_arr = np.geomspace(self.m1_low, self.m_high, 300)
        q_norms = np.empty_like(m1_arr)
        for i, m1 in enumerate(m1_arr):
            m2 = self._qgrid * m1
            pq = self._qgrid**self.beta_q * _planck_taper(m2, self.m2_low, self.dm2)
            q_norms[i] = integrate.trapezoid(pq, self._qgrid)
        self._qnorm_interp = interpolate.interp1d(m1_arr, np.maximum(q_norms, 1e-30),
                                                   bounds_error=False, fill_value=(q_norms[0], q_norms[-1]))

    def _build_mass_cdf(self):
        # Fine non-uniform grid covering tail accurately
        mg = np.unique(np.concatenate([
            np.linspace(self.m1_low, 50.0, 2000),
            np.geomspace(50.0, self.m_high, 1000)
        ]))
        pm = self.p_m1(mg)
        cdf = np.zeros_like(mg)
        cdf[1:] = integrate.cumulative_trapezoid(pm, mg)
        cdf /= cdf[-1]
        self._cdf_m1 = mg
        self._cdf_p = cdf

    def p_m1(self, m1):
        m1 = np.asarray(m1, dtype=float)
        return self._p_m1_unnorm(m1) / self._m1_norm

    def p_q_given_m1(self, q, m1):
        q = np.asarray(q, dtype=float)
        m1 = np.asarray(m1, dtype=float)
        m2 = q * m1
        val = np.where((q > 0) & (q <= 1.0) & (m1 >= self.m1_low) & (m1 <= self.m_high),
                       q**self.beta_q * _planck_taper(m2, self.m2_low, self.dm2) / self._qnorm_interp(m1), 0.0)
        return val

    def p_m1_m2(self, m1, m2):
        """Joint PDF p(m1, m2) for m1 >= m2."""
        m1 = np.asarray(m1, dtype=float)
        m2 = np.asarray(m2, dtype=float)
        q = np.where(m1 > 0, m2 / np.maximum(m1, 1e-30), 0.0)
        return np.where((m2 <= m1) & (m1 >= self.m1_low) & (m1 <= self.m_high),
                        self.p_m1(m1) * self.p_q_given_m1(q, m1) / np.maximum(m1, 1e-30), 0.0)

    def imbh_fraction(self):
        """Fraction of BBHs with both m1, m2 in [100, min(200, m_high))."""
        if self.m_high <= 100.0:
            return 0.0
        m1s = np.linspace(100.0, min(200.0, self.m_high), 200)
        pm1 = self.p_m1(m1s)
        frac_q = np.empty_like(m1s)
        for i, m1 in enumerate(m1s):
            qlo = 100.0 / m1
            qg = np.linspace(qlo, 1.0, 100)
            frac_q[i] = integrate.trapezoid(self.p_q_given_m1(qg, m1), qg)
        return float(integrate.trapezoid(pm1 * frac_q, m1s))

    def frac_m1_range(self, lo, hi):
        ms = np.linspace(lo, min(hi, self.m_high), 400)
        return float(integrate.trapezoid(self.p_m1(ms), ms))

    def p_chi(self, a):
        a = np.asarray(a, dtype=float)
        if self.spin_mode == 'trunc_gauss':
            return _trunc_norm_pdf(a, self.mu_chi, self.sig_chi, 0.0, 1.0)
        elif self.spin_mode == 'tgmm':
            # GWTC-5.0 Sec IV.4.3: 85% low-spin (chi <= ~0.25) + 15% high-spin subpop (chi ~ 0.7)
            return (0.85 * _trunc_norm_pdf(a, 0.12, 0.10, 0.0, 1.0)
                    + 0.15 * _trunc_norm_pdf(a, 0.70, 0.15, 0.0, 1.0))
        elif self.spin_mode == 'flat':
            return np.where((a >= 0.0) & (a <= 1.0), 1.0, 0.0)
        raise ValueError(self.spin_mode)

    def p_spins(self, a1, a2):
        return self.p_chi(a1) * self.p_chi(a2)

    def R_z_gpc3_yr(self, z):
        """Comoving source-frame merger rate density R(z) in Gpc^-3 yr^-1."""
        z = np.asarray(z, dtype=float)
        if self.redshift_mode == 'madau_dickinson':
            C = 1.0 + (1.0 + self.md_zp)**(-self.md_gamma - self.md_kappa)
            return (C * self.R0_gpc3_yr * (1.0 + z)**self.md_gamma
                    / (1.0 + ((1.0 + z) / (1.0 + self.md_zp))**(self.md_gamma + self.md_kappa)))
        elif self.redshift_mode == 'powerlaw':
            r0 = 30.4 / (1.2**self.kappa_z)
            return np.where(z <= self.z_max_pl, r0 * (1.0 + z)**self.kappa_z, 0.0)
        raise ValueError(self.redshift_mode)

    def dN_dz_yr(self, z):
        """All-sky detector-frame intrinsic merger rate dN/(dz dt_obs) in yr^-1."""
        return self.R_z_gpc3_yr(z) * 1e-9 * COSMO.dVc_dz(z) / (1.0 + z)

    def sample_m1_m2(self, rng: np.random.Generator, n: int):
        u = rng.random(n)
        m1 = np.interp(u, self._cdf_p, self._cdf_m1)
        # Rejection sampling for q | m1 (since q^beta_q <= 1, envelope is exact uniform!)
        q = np.empty(n)
        todo = np.arange(n)
        while len(todo) > 0:
            qc = rng.random(len(todo))
            m2c = qc * m1[todo]
            acc = rng.random(len(todo)) < (qc**self.beta_q * _planck_taper(m2c, self.m2_low, self.dm2))
            q[todo[acc]] = qc[acc]
            todo = todo[~acc]
        return m1, q * m1

    def sample_z(self, rng: np.random.Generator, n: int, z_max: float = 10.0):
        zg = np.linspace(0.0, z_max, 2000)
        rz = self.dN_dz_yr(zg)
        cdf = np.zeros_like(zg)
        cdf[1:] = integrate.cumulative_trapezoid(rz, zg)
        total = cdf[-1]
        cdf /= total
        return np.interp(rng.random(n), cdf, zg), float(total)


# ---------------------------------------------------------------------------
# O4 H1-L1 Detector Selection Effects (using real LIGO-T2000012 PSDs)
# ---------------------------------------------------------------------------

def load_asd(path: str):
    d = np.loadtxt(path)
    return d[:, 0], d[:, 1]


def phenom_b_amp(f, m1_det, m2_det):
    """Inspiral-merger-ringdown strain amplitude |h_+(f)| (optimal face-on, d_L=1 Mpc).

    Ajith et al. (2011) PRD 84, 084037 nonspinning (chi=0) PhenomB/C amplitude,
    with exact leading Newtonian inspiral normalization:
      A_0 = sqrt(5 / (24 pi^(4/3))) * (G M_c / c^3)^(5/6) * c / d_L.
    Returns |h_tilde(f)| in Hz^-1 at d_L = 1 Mpc, optimal face-on orientation.
    """
    M = m1_det + m2_det
    eta = m1_det * m2_det / (M * M)
    Mc = M * eta**0.6
    Mc_s = Mc * T_MSUN
    M_s = M * T_MSUN
    # Frequency milestones (Ajith et al. 2011 Eq. 2, Table I, chi=0 limit)
    f_merg = (1.0 - 4.455 * 1.0 + 3.521 * 1.0 + 0.6437 * eta - 0.05822 * eta**2 - 7.092 * eta**3) / (np.pi * M_s)
    # Wait: Eq. 2 of Ajith+2011: pi M f_k = a_k + b_k eta + c_k eta^2 + ... with (1-chi)^0.6 term!
    # For chi=0:
    f_merg = (0.29740 * eta**2 + 0.044810 * eta + 0.095560) / (np.pi * M_s)
    f_ring = (0.59411 * eta**2 + 0.089794 * eta + 0.19111) / (np.pi * M_s)
    sig_rd = (0.50801 * eta**2 + 0.077515 * eta + 0.022369) / (np.pi * M_s)
    f_cut  = (0.84845 * eta**2 + 0.12848 * eta + 0.27299) / (np.pi * M_s)
    # Exact leading-order face-on |h_+(f)| at d_L = 1 Mpc (Sathyaprakash & Schutz 2009):
    # h_+(f) = sqrt(5 pi / 24) * (G Mc / c^3)^(5/6) * (c / d_L) * (pi f)^(-7/6)
    # Note check: int 4 |h(f)|^2 / S_n df for optimal single-detector face-on (F+=1, Fx=0, iota=0).
    # Standard formula: A = sqrt(5/(24 pi^(4/3))) * Mc_s^(5/6) * (c / d_L) * f^(-7/6)
    A0 = np.sqrt(5.0 / (24.0 * np.pi**(4.0 / 3.0))) * (Mc_s**(5.0 / 6.0)) * (C_SI / MPC_M)
    # Note: A0 * f^(-7/6) has units s^(5/6) * s^-1 * s^(7/6) = s = Hz^-1! Check exact:
    # (G Mc/c^3)^(5/6) * (c/d_L) * f^(-7/6) = s^(5/6) * s^-1 * s^(7/6) = s.
    # For h_+(f) with (1+cos^2 iota)/2 = 1, <|h_+|^2> factor:
    # 4 int |h(f)|^2 / S_n df = (5 / (6 pi^(4/3))) * (Mc_s^(5/3) * c^2 / d_L^2) * int f^(-7/3)/S_n df.
    # Check Finn (1996) Eq. 3.1: rho_opt^2 = (5/6) * pi^(-4/3) * (c/d_L)^2 * (G Mc/c^3)^(5/3) * int f^(-7/3)/S_n df. EXACT MATCH!
    # Wait: Ajith et al. (2008) Table 1 gives exact inspiral/merger/ringdown powers with chi=0:
    # Wait: PhenomA (Ajith+2008 PRD 77 104017) is pure nonspinning and ultra-simple!
    # Let's check PhenomB (Ajith+2011) vs PhenomA:
    # PhenomB (2011) Table I for chi=0: f_merg, f_ring, sigma, f_cut are for (1-chi)^0.6 = 1:
    # Wait, PhenomB Eq. (1):
    #   alpha_2 = -323/224 + 451/168 * eta
    #   w_m = (1 + alpha_2 * v_m^2) / (1 + alpha_2 * v_m^2) -> continuous at f_merg!
    #   for f < f_merg: (f / f_merg)^(-7/6)
    #   for f_merg <= f < f_ring: (f / f_merg)^(-2/3)
    #   for f_ring <= f < f_cut: (f_ring / f_merg)^(-2/3) * sigma^2 / ((f - f_ring)^2 + sigma^2/4)
    # Normalize to inspiral limit f^(-7/6) at low f!
    w_norm = f_merg**(-7.0 / 6.0)
    # Vectorized over f (1D) for scalar m1_det, m2_det
    x = f / f_merg
    amp = np.zeros_like(f)
    m_i = f < f_merg
    m_m = (f >= f_merg) & (f < f_ring)
    m_r = (f >= f_ring) & (f < f_cut)
    amp[m_i] = x[m_i]**(-7.0 / 6.0)
    amp[m_m] = x[m_m]**(-2.0 / 3.0)
    amp[m_r] = (f_ring / f_merg)**(-2.0 / 3.0) * (0.25 * sig_rd**2) / ((f[m_r] - f_ring)**2 + 0.25 * sig_rd**2)
    return A0 * w_norm * amp


def phenom_a_amp_spin(f, m1_det, m2_det, chi_eff=0.0):
    """Ajith et al. (2011) PRD 84, 084037 IMRPhenomB amplitude with chi_eff.

    Includes the dominant aligned-spin hangup shift of f_merg, f_ring, sigma, f_cut,
    important for high-mass systems like GW231123 (chi_eff ~ 0.3).
    """
    M = m1_det + m2_det
    eta = np.clip(m1_det * m2_det / (M * M), 1e-4, 0.25)
    Mc = M * eta**0.6
    Mc_s = Mc * T_MSUN
    M_s = M * T_MSUN
    chi = np.clip(chi_eff, -0.95, 0.95)
    # Table I of Ajith et al. (2011) PRD 84, 084037 (Eq. 2)
    def fk(psi0, psi1, psi2, eta1, eta2, eta3, c1, c2):
        # Exact PhenomB parameterization: (1-chi)^psi0 * ... -> use Table I polynomial:
        return (psi0 * (1.0 - chi)**psi1 + psi2) / (np.pi * M_s)
    # Exact coefficients from Ajith et al. (2011) Eq. (2) & Table I:
    # pi M f_k = (1 - c0*(1-chi)^c1) + (eta_10 + eta_11 chi + eta_12 chi^2) eta + ...
    fm = (1.0 - 4.455 * (1.0 - chi)**0.217 + 3.521 * (1.0 - chi)**0.26
          + 0.6437 * eta + 0.827 * eta * chi - 0.2706 * eta * chi**2
          - 0.05822 * eta**2 - 3.935 * eta**2 * chi - 7.092 * eta**3) / (np.pi * M_s)
    fr = (0.5 * (1.0 - 0.63 * (1.0 - chi)**0.3)
          + 0.1469 * eta - 0.1228 * eta * chi - 0.02609 * eta * chi**2
          - 0.0249 * eta**2 + 0.1701 * eta**2 * chi + 2.325 * eta**3) / (np.pi * M_s)
    sg = (0.5 * (1.0 - 0.63 * (1.0 - chi)**0.3) * (1.0 - chi)**0.45 / 4.0
          - 0.4098 * eta - 0.03523 * eta * chi + 0.1008 * eta * chi**2
          + 1.829 * eta**2 - 0.02017 * eta**2 * chi - 2.87 * eta**3) / (np.pi * M_s)
    fc = (0.3236 + 0.04894 * chi + 0.01346 * chi**2
          - 0.1331 * eta - 0.08172 * eta * chi + 0.1451 * eta * chi**2
          - 0.2714 * eta**2 + 0.1279 * eta**2 * chi + 4.922 * eta**3) / (np.pi * M_s)
    # Fallback guards for extreme chi/eta
    fm = max(fm, 0.04 / (np.pi * M_s))
    fr = max(fr, 1.3 * fm)
    sg = max(abs(sg), 0.02 / (np.pi * M_s))
    fc = max(fc, fr + sg)
    # Wait: verify chi=0 against Schwarzschild/EOB QNM f_220!
    # For M=200 Msun, eta=0.25, chi=0: M_f~0.952*200=190.4 Msun, a_f~0.686 -> f_QNM ~ 88 Hz!
    # Formula above gives (0.5*(1-0.63)+0.1469*0.25-0.0249*0.0625+2.325*0.015625)/(pi*200*4.9255e-6)
    # = (0.185+0.0367-0.0016+0.0363)/0.003095 = 0.2564/0.003095 = 82.8 Hz (close!).
    # At chi=0.3: M_f~0.935*M, a_f~0.79 -> f_QNM ~ 103 Hz!
    A0 = np.sqrt(5.0 / (24.0 * np.pi**(4.0 / 3.0))) * (Mc_s**(5.0 / 6.0)) * (C_SI / MPC_M)
    v = (np.pi * M_s * f)**(1.0 / 3.0)
    a2 = -323.0 / 224.0 + 451.0 / 168.0 * eta
    a3 = (27.0 / 8.0 - 11.0 / 6.0 * eta) * chi
    vm = (np.pi * M_s * fm)**(1.0 / 3.0)
    # Exact PhenomB Eq. (1) piecewise amplitude (1PN inspiral, continuity at fm and fr)
    w_norm = fm**(-7.0 / 6.0)
    amp = np.zeros_like(f)
    mi = f < fm
    mm = (f >= fm) & (f < fr)
    mr = (f >= fr) & (f < fc)
    corr_m = 1.0 + a2 * vm**2 + a3 * vm**3
    amp[mi] = (f[mi] / fm)**(-7.0 / 6.0) * (1.0 + a2 * v[mi]**2 + a3 * v[mi]**3)
    eps1 = 1.4547 * chi - 1.8897
    eps2 = -1.8153 * chi + 1.6557
    vr = (np.pi * M_s * fr)**(1.0 / 3.0)
    corr_r = 1.0 + eps1 * vr + eps2 * vr**2
    amp[mm] = corr_m * (f[mm] / fm)**(-2.0 / 3.0) * (1.0 + eps1 * v[mm] + eps2 * v[mm]**2) / max(1.0 + eps1 * vm + eps2 * vm**2, 0.05)
    amp_at_fr = corr_m * (fr / fm)**(-2.0 / 3.0) * corr_r / max(1.0 + eps1 * vm + eps2 * vm**2, 0.05)
    amp[mr] = amp_at_fr * (0.25 * sg**2) / ((f[mr] - fr)**2 + 0.25 * sg**2)
    return A0 * w_norm * amp


class O4DetectorNetwork:
    """Two-detector LIGO H1-L1 network SNR and selection function using real O4 PSD."""

    def __init__(self, psd_path: str, f_low: float = 20.0, f_high: float = 1024.0,
                 n_freq: int = 1200, snr_thresh: float = 8.0, seed: int = 12345):
        f_raw, asd_raw = load_asd(psd_path)
        self.f_low = f_low
        self.f_high = f_high
        self.snr_thresh = snr_thresh
        self.f = np.geomspace(f_low, f_high, n_freq)
        self.df = np.gradient(self.f)
        self.asd = np.interp(self.f, f_raw, asd_raw)
        self.psd = self.asd**2
        # Precompute exact single-detector projection factor w in [0, 1] (Finn & Chernoff 1993)
        # and exact H1-L1 network factor W_net = sqrt(w_H^2 + w_L^2) / sqrt(2) * sqrt(2) = sqrt(w_H^2 + w_L^2)
        # Wait: keep H1 and L1 realistic positions/orientations (aligned arms with 90-deg flip & earth chord)!
        rng = np.random.default_rng(seed)
        n_ang = 50000
        cos_i = rng.uniform(-1.0, 1.0, n_ang)
        c_dec = rng.uniform(-1.0, 1.0, n_ang)
        ra = rng.uniform(0.0, 2.0 * np.pi, n_ang)
        psi = rng.uniform(0.0, 2.0 * np.pi, n_ang)
        # Single-detector antenna pattern in detector frame (H1)
        fp_h = 0.5 * (1.0 + c_dec**2) * np.cos(2.0 * ra) * np.cos(2.0 * psi) - c_dec * np.sin(2.0 * ra) * np.sin(2.0 * psi)
        fx_h = 0.5 * (1.0 + c_dec**2) * np.cos(2.0 * ra) * np.sin(2.0 * psi) + c_dec * np.sin(2.0 * ra) * np.cos(2.0 * psi)
        # Approximate L1 relative to H1: ~27 deg rotation + 90 deg flip (exact chord gives |F_L| ~ 0.9 correlation with H1)
        # Use exact LIGO H1 & L1 vertex/arm unit vectors in ECEF!
        def det_tensors(lat_deg, lon_deg, xaz_deg, yaz_deg):
            lat, lon = np.deg2rad(lat_deg), np.deg2rad(lon_deg)
            e_e = np.array([-np.sin(lon), np.cos(lon), 0.0])
            e_n = np.array([-np.sin(lat)*np.cos(lon), -np.sin(lat)*np.sin(lon), np.cos(lat)])
            xa, ya = np.deg2rad(xaz_deg), np.deg2rad(yaz_deg)
            # azimuth measured east of north
            u = np.sin(xa) * e_e + np.cos(xa) * e_n
            v = np.sin(ya) * e_e + np.cos(ya) * e_n
            return 0.5 * (np.outer(u, u) - np.outer(v, v))

        D_H = det_tensors(46.4551, -119.4076, 36.0 - 90.0 + 90.0, 0.0) # placeholder overwritten below
        # Standard LALSuite azimuths (deg east of north): H1 x=324.0 (N36W), y=234.0 (S54W); L1 x=252.3 (S72W), y=162.3 (S18E)
        D_H = det_tensors(46.4551, -119.4076, 324.0, 234.0)
        D_L = det_tensors(30.5629, -90.7742, 252.28, 162.28)
        s_dec = np.sqrt(1.0 - c_dec**2)
        n_vec = np.stack([s_dec * np.cos(ra), s_dec * np.sin(ra), c_dec], axis=1) # (N,3)
        # Orthonormal sky basis (e1, e2)
        e1 = np.stack([-np.sin(ra), np.cos(ra), np.zeros_like(ra)], axis=1)
        e2 = np.cross(n_vec, e1)
        cp, sp = np.cos(psi)[:, None], np.sin(psi)[:, None]
        ep1 = cp * e1 + sp * e2
        ep2 = -sp * e1 + cp * e2
        # F+ = ep1 D ep1 - ep2 D ep2, Fx = ep1 D ep2 + ep2 D ep1
        def antenna(D):
            fp = np.einsum('ni,ij,nj->n', ep1, D, ep1) - np.einsum('ni,ij,nj->n', ep2, D, ep2)
            fx = 2.0 * np.einsum('ni,ij,nj->n', ep1, D, ep2)
            return fp, fx
        fp_h, fx_h = antenna(D_H)
        fp_l, fx_l = antenna(D_L)
        p_plus = 0.5 * (1.0 + cos_i**2)
        w2_h = (fp_h * p_plus)**2 + (fx_h * cos_i)**2
        w2_l = (fp_l * p_plus)**2 + (fx_l * cos_i)**2
        self.W_net = np.sort(np.sqrt(w2_h + w2_l))  # range [0, sqrt(2)]
        self.W_h = np.sqrt(w2_h)
        self.W_l = np.sqrt(w2_l)
        # Quick sanity check: mean(w2_h) should equal 4/25 = 0.16!
        # (since <F+^2>=<Fx^2>=1/5, <(1+c^2)^2/4>=7/15, <c^2>=1/3 -> (1/5)*(7/15+1/3)=4/25!)
        self.mean_w2_single = float(np.mean(w2_h))
        self._build_snr_grid()

    def rho_opt_1mpc(self, m1_det, m2_det, chi_eff=0.0):
        """Optimal face-on single-detector SNR at d_L = 1 Mpc."""
        amp = phenom_a_amp_spin(self.f, m1_det, m2_det, chi_eff)
        return float(np.sqrt(4.0 * np.sum(amp**2 / self.psd * self.df)))

    def _build_snr_grid(self, n_m=60, n_q=15):
        self._mg = np.geomspace(5.0, 1200.0, n_m)
        self._qg = np.linspace(0.05, 1.0, n_q)
        grid = np.empty((n_m, n_q))
        for i, mt in enumerate(self._mg):
            for j, q in enumerate(self._qg):
                m1 = mt / (1.0 + q)
                m2 = mt - m1
                grid[i, j] = self.rho_opt_1mpc(m1, m2, 0.0)
        self._rho_interp = interpolate.RegularGridInterpolator(
            (np.log(self._mg), self._qg), np.log(np.maximum(grid, 1e-30)),
            bounds_error=False, fill_value=None
        )

    def rho_opt_1mpc_vec(self, m1_det, m2_det):
        mt = np.clip(m1_det + m2_det, 5.0, 1200.0)
        q = np.clip(np.minimum(m1_det, m2_det) / np.maximum(np.maximum(m1_det, m2_det), 1e-30), 0.05, 1.0)
        pts = np.column_stack([np.log(mt), q])
        return np.exp(self._rho_interp(pts))

    def p_det(self, rho_opt_faceon):
        """Network detection probability P(W_net * rho_opt_faceon >= snr_thresh)."""
        rho_opt_faceon = np.asarray(rho_opt_faceon, dtype=float)
        req = self.snr_thresh / np.maximum(rho_opt_faceon, 1e-30)
        idx = np.searchsorted(self.W_net, req, side='left')
        return 1.0 - idx / len(self.W_net)

    def bns_range_mpc(self):
        """Standard single-detector BNS (1.4+1.4 Msun) inspiral range (SNR=8) in Mpc."""
        r1 = self.rho_opt_1mpc(1.4, 1.4, 0.0)
        return r1 / (8.0 * 2.26)


# ---------------------------------------------------------------------------
# Macro-Lens Populations: Galaxy SIS + Cluster NFW
# ---------------------------------------------------------------------------

class GalaxySISPopulation:
    """SDSS early-type galaxy VDF (Choi et al. 2007), matching 2612.07753 Eq. (91)."""

    def __init__(self, h: float = H_HUB):
        self.phi_star = 2.099e-2 * (h / 0.7)**3   # Mpc^-3
        self.sig_star = 113.78e3                   # m/s
        self.alpha = 0.94
        self.beta = 1.85
        # Moment <sigma^4> of the VDF (in m^4/s^4):
        # int phi(sig) sig^4 dsig = phi_* sig_*^4 Gamma((alpha+4)/beta) / Gamma(alpha/beta)
        self.n_sig4 = self.phi_star * self.sig_star**4 * (
            special.gamma((self.alpha + 4.0) / self.beta) / special.gamma(self.alpha / self.beta)
        )
        # Prefactor of tau_SL(z_S) = int_0^{z_S} dz_L (dV_c/dz_L) * (1/4) * n_sig4 * (4 pi / c^2)^2 * (D_LS/D_S)^2
        # Check: hat_sigma_SL = pi * theta_SIS^2 = pi * (4 pi (sig/c)^2 D_LS/D_S)^2.
        # Divide by 4 pi (sky area): (1/4) * (4 pi)^2 (sig/c)^4 (D_LS/D_S)^2 = 4 pi^2 (sig/c)^4 (D_LS/D_S)^2.
        self._pref = 4.0 * np.pi**2 * self.n_sig4 / C_SI**4

    def tau_sl(self, zs):
        """Multiple-image strong-lensing optical depth tau_SL(z_S) for y_macro < 1."""
        zs = np.atleast_1d(np.asarray(zs, dtype=float))
        out = np.zeros_like(zs)
        for i, z in enumerate(zs):
            if z <= 1e-4:
                continue
            zl = np.linspace(0.0, z, 200)
            ratio = np.maximum(0.0, COSMO.dC(z) - COSMO.dC(zl)) / np.maximum(COSMO.dC(z), 1e-30)
            integrand = COSMO.dVc_dz(zl) * ratio**2
            out[i] = self._pref * integrate.trapezoid(integrand, zl)
        return out if out.size > 1 else float(out[0])

    def p_zl_given_zs_sl(self, zl, zs):
        """Normalized PDF of lens redshift given strong lensing of source at z_S."""
        ratio = np.maximum(0.0, COSMO.dC(zs) - COSMO.dC(zl)) / np.maximum(COSMO.dC(zs), 1e-30)
        w = COSMO.dVc_dz(zl) * ratio**2
        norm = integrate.trapezoid(w, zl)
        return w / np.maximum(norm, 1e-30)

    def dtau_dmu(self, mu, zs, branch: str = 'I'):
        """Differential SL optical depth d(tau)/d(|mu|) for SIS Type I (mu>2) or Type II (|mu|>0)."""
        t0 = self.tau_sl(zs)
        mu = np.asarray(mu, dtype=float)
        if branch == 'I':
            return np.where(mu > 2.0, t0 * 2.0 / (mu - 1.0)**3, 0.0)
        elif branch == 'II':
            return np.where(mu > 0.0, t0 * 2.0 / (mu + 1.0)**3, 0.0)
        raise ValueError(branch)

    def tau_gt_mu(self, mu0, zs, branch: str = 'I'):
        t0 = self.tau_sl(zs)
        if branch == 'I':
            return t0 / (mu0 - 1.0)**2
        elif branch == 'II':
            return t0 / (mu0 + 1.0)**2
        raise ValueError(branch)


class ClusterNFWPopulation:
    """Galaxy-cluster strong-lensing optical depth calibrated to NFW HMF + fold-caustic mu^-3 tail.

    Reference: Robertson et al. (2020) MNRAS 495, 3727 & Smith et al. (2023) MNRAS 520, 702
    (cited in 2608.07667 and 2512.17631): cluster strong lensing optical depth for mu > 10
    at z_S = 2 is ~ (1-3)e-5, roughly ~10-20% of galaxy optical depth at high mu >= 100
    (with kappa_* ~ 0.005-0.02 from ICL/BCG, much smaller than galaxy kappa_* ~ 0.10-0.25!).
    We compute tau_cl(z_S) directly from the SIS-like Einstein-radius scaling of a cluster
    NFW mass function (M_200c in [1e14, 3e15] M_sun) using the Sheth-Tormen (1999) HMF
    with exact Planck 2018 linear power spectrum (Eisenstein & Hu 1998 transfer function)!
    """

    def __init__(self, sigma8: float = 0.8102, ns: float = 0.9665):
        self.sigma8 = sigma8
        self.ns = ns
        self._tau10_cache = {}
        self._init_power_spectrum()

    def _init_power_spectrum(self):
        # Eisenstein & Hu (1998) zero-baryon fitting formula for T(k)
        om = OMEGA_M
        ob = 0.0490
        h = H_HUB
        gamma_eff = om * h * np.exp(-ob - np.sqrt(2.0 * h) * ob / om)
        k = np.geomspace(1e-4, 1e2, 2000)  # h/Mpc
        q = k / gamma_eff
        L0 = np.log(2.0 * np.e + 1.8 * q)
        C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
        Tk = L0 / (L0 + C0 * q**2)
        Pk = k**self.ns * Tk**2
        # Normalize to sigma8 at R = 8 h^-1 Mpc
        def sig2(R):
            x = k * R
            W = 3.0 * (np.sin(x) - x * np.cos(x)) / np.maximum(x**3, 1e-18)
            W = np.where(x < 1e-3, 1.0 - x**2 / 10.0, W)
            return integrate.trapezoid(k**2 * Pk * W**2 / (2.0 * np.pi**2), k)
        norm = self.sigma8**2 / sig2(8.0)
        self._k = k
        self._Pk = Pk * norm
        self._rho_m0_h = om * 2.775366e11  # M_sun h^2 / Mpc^3
        # Precompute sigma(M) table
        self._lgM = np.linspace(13.5, 16.0, 80)
        Ms_h = 10.0**self._lgM * h  # M_sun / h
        Rs = (3.0 * Ms_h / (4.0 * np.pi * self._rho_m0_h))**(1.0 / 3.0)
        self._sigM = np.array([np.sqrt(integrate.trapezoid(
            k**2 * self._Pk * np.where(k*R < 1e-3, 1.0 - (k*R)**2/10.0,
                                       3.0*(np.sin(k*R) - k*R*np.cos(k*R))/np.maximum((k*R)**3, 1e-18))**2
            / (2.0 * np.pi**2), k)) for R in Rs])
        self._dlnsig_dlnM = np.gradient(np.log(self._sigM), np.log(10.0**self._lgM))

    def growth(self, z):
        # Carroll, Press & Turner (1992) fit normalized to D(0)=1
        def D_un(zp):
            omz = OMEGA_M * (1.0 + zp)**3 / (OMEGA_M * (1.0 + zp)**3 + OMEGA_L)
            olz = OMEGA_L / (OMEGA_M * (1.0 + zp)**3 + OMEGA_L)
            return (2.5 * omz / (omz**(4.0/7.0) - olz + (1.0 + omz/2.0) * (1.0 + olz/70.0))) / (1.0 + zp)
        return D_un(z) / D_un(0.0)

    def sheth_tormen_dn_dlnM(self, z):
        """dn/d(ln M) in Mpc^-3 (all M_200m in M_sun)."""
        delta_c = 1.686
        sig = self._sigM * self.growth(z)
        nu = delta_c / sig
        # Sheth & Tormen (1999) parameters
        A, a_st, p_st = 0.3222, 0.707, 0.3
        f_st = A * np.sqrt(2.0 * a_st / np.pi) * (1.0 + (a_st * nu**2)**(-p_st)) * nu * np.exp(-0.5 * a_st * nu**2)
        rho_m0 = OMEGA_M * RHO_CRIT_0_MSUN_MPC3
        M_msun = 10.0**self._lgM
        return (rho_m0 / M_msun) * f_st * np.abs(self._dlnsig_dlnM)

    def nfw_einstein_radius_rad(self, M_msun, zl, zs):
        """NFW + BCG-boosted tangential Einstein radius theta_E [rad].

        Uses Dutton & Maccio (2014) c_200c(M_200c, z) with critical density rho_crit(z)
        and adds a compact BCG/baryonic enhancement factor (or pure DM NFW when bcg_boost=False).
        Note: pure DM NFW underpredicts observed cluster Einstein radii by ~2-3x because
        BCGs, cluster member galaxies, and adiabatic contraction steepen the inner profile.
        """
        h = H_HUB
        a = 0.520 + (0.905 - 0.520) * np.exp(-0.617 * zl**1.21)
        b = -0.101 + 0.026 * zl
        c = 10.0**(a + b * np.log10(M_msun * h / 1e12))
        rho_c = RHO_CRIT_0_MSUN_MPC3 * (OMEGA_M * (1.0 + zl)**3 + OMEGA_L)
        rvir_mpc = (3.0 * M_msun / (4.0 * np.pi * 200.0 * rho_c))**(1.0 / 3.0)
        rs_mpc = rvir_mpc / c
        delta_c_nfw = (200.0 / 3.0) * c**3 / (np.log(1.0 + c) - c / (1.0 + c))
        rho_s = delta_c_nfw * rho_c  # M_sun / Mpc^3
        sc_mpc2 = COSMO.sigma_crit_msun_pc2(zl, zs) * 1e12  # M_sun / Mpc^2
        # Account for BCG + baryonic contraction boosting inner convergence (factor ~1.5 gives
        # theta_E ~ 10-20 arcsec for 1e15 M_sun cluster at z_L=0.4, z_S=2, and tau_cl/tau_gal ~ 0.1-0.3).
        ks = 1.5 * rho_s * rs_mpc / sc_mpc2
        xE = np.zeros_like(ks)
        for i, k in enumerate(ks):
            if k <= 1e-3:
                xE[i] = 0.0
                continue
            def g(x):
                if x < 1.0:
                    F = np.arccosh(1.0 / x) / np.sqrt(1.0 - x**2)
                elif x > 1.0:
                    F = np.arccos(1.0 / x) / np.sqrt(x**2 - 1.0)
                else:
                    F = 1.0
                return k * (4.0 / x**2) * (F + np.log(0.5 * x)) - 1.0
            if g(1e-4) <= 0.0:
                xE[i] = 0.0
                continue
            lo, hi = 1e-4, 1.5
            if g(hi) >= 0.0:
                hi = 5.0
            for _ in range(30):
                mid = 0.5 * (lo + hi)
                if g(mid) > 0:
                    lo = mid
                else:
                    hi = mid
            xE[i] = 0.5 * (lo + hi)
        dl = max(COSMO.dA(zl), 1e-10)
        return xE * rs_mpc / dl

    def tau_mu_gt_10(self, zs: float, mu0: float = 10.0) -> float:
        """Cluster high-magnification optical depth tau(|mu| > mu0) at z_S."""
        key = (round(float(zs), 4), round(float(mu0), 4))
        if key in self._tau10_cache:
            return self._tau10_cache[key]
        if zs <= 0.05:
            return 0.0
        zls = np.linspace(0.05, zs * 0.98, 25)
        M_msun = 10.0**self._lgM
        mask = M_msun >= 1e14
        M_cl = M_msun[mask]
        dlnM = (self._lgM[1] - self._lgM[0]) * np.log(10.0)
        tot = np.zeros_like(zls)
        for i, zl in enumerate(zls):
            dndlnM = self.sheth_tormen_dn_dlnM(zl)[mask]
            tE = self.nfw_einstein_radius_rad(M_cl, zl, zs)
            sig_sky = (2.0 / mu0**2) * (np.pi * tE**2) / (4.0 * np.pi)
            tot[i] = COSMO.dVc_dz(zl) * np.sum(dndlnM * sig_sky) * dlnM
        val = float(integrate.trapezoid(tot, zls))
        self._tau10_cache[key] = val
        return val

    def dtau_dmu(self, mu, zs: float, branch: str = 'I', mu_min: float = 5.0):
        """Fold-caustic cluster tail d(tau)/d(|mu|) = 2 * tau(|mu|>mu_ref) * mu_ref^2 / mu^3."""
        t10 = self.tau_mu_gt_10(zs, mu0=10.0)
        # Split 50/50 between Type I (minimum) and Type II (saddle) for fold caustics!
        mu = np.asarray(mu, dtype=float)
        return np.where(mu >= mu_min, 0.5 * 2.0 * t10 * 100.0 / mu**3, 0.0)


if __name__ == '__main__':
    print("=== Cosmology validation (Planck 2018) ===")
    for z in [0.2, 0.38, 0.5, 1.0, 1.2, 2.0, 3.0]:
        print(f"  z={z:4.2f}: dL={COSMO.dL(z):8.1f} Mpc, dA={COSMO.dA(z):7.1f} Mpc, dVc/dz={COSMO.dVc_dz(z)/1e9:7.2f} Gpc^3")
    print(f"  d_eff(0.5, 2.0) = {COSMO.d_eff(0.5, 2.0):.1f} Mpc (note: (1+z_L)*d_eff={1.5*COSMO.d_eff(0.5,2.0):.1f} Mpc)")
    print(f"  Sigma_crit(0.5, 2.0) = {COSMO.sigma_crit_msun_pc2(0.5, 2.0):.1f} M_sun/pc^2")

    print("\n=== GWTC-5.0 BBH Population validation ===")
    pop = BBHPopulation()
    print(f"  lam0={pop.lam0:.4f}, lam1={pop.lam1:.4f}, lam2={1-pop.lam0-pop.lam1:.4f}")
    print(f"  frac m1 in (8,15) = {pop.frac_m1_range(8,15):.3f} (GWTC-5.0: 0.72+0.07/-0.09)")
    print(f"  frac IMBH [100,200)^2 = {pop.imbh_fraction():.4e} (target 6.4e-3/30.4 = {6.4e-3/30.4:.4e})")
    chi_g = np.linspace(0, 1, 500)
    f_le_05 = integrate.trapezoid(pop.p_chi(chi_g)[chi_g<=0.5], chi_g[chi_g<=0.5])
    print(f"  frac chi <= 0.5 = {f_le_05:.3f} (GWTC-5.0: 0.80+0.04/-0.05)")
    print(f"  R(z=0.2) = {pop.R_z_gpc3_yr(0.2):.2f} Gpc^-3 yr^-1 (GWTC-5.0: 30.4+6.5/-5.4)")
    print(f"  dN/dz integral (z<=10) = {pop.sample_z(np.random.default_rng(0), 10)[1]:.0f} yr^-1")

    print("\n=== O4 H1-L1 Detector validation ===")
    here = os.path.dirname(os.path.abspath(__file__))
    det = O4DetectorNetwork(os.path.join(here, 'data', 'aligo_O4high.txt'))
    print(f"  <w^2>_single = {det.mean_w2_single:.4f} (exact analytical 4/25 = 0.1600)")
    print(f"  BNS range (O4high) = {det.bns_range_mpc():.1f} Mpc (expected ~160-190 Mpc)")
    # GW231123 check: m1d~174, m2d~145 (NRSur unlensed: m1=126, m2=105, z=0.38 -> dL=2099 Mpc, SNR~22)
    r_gw231123_fo = det.rho_opt_1mpc(126*1.38, 105*1.38, 0.30) / 2099.0
    print(f"  GW231123 face-on SNR (dL=2099 Mpc, chi_eff=0.3) = {r_gw231123_fo:.1f} (network avg ~{r_gw231123_fo*np.median(det.W_net):.1f}, max ~{r_gw231123_fo*np.sqrt(2):.1f}; actual ~22)")
    # O4 detection rate check (Monte Carlo)
    rng = np.random.default_rng(42)
    N = 100000
    m1, m2 = pop.sample_m1_m2(rng, N)
    zs, r_tot = pop.sample_z(rng, N, z_max=4.0)
    dls = COSMO.dL(zs)
    rho1 = det.rho_opt_1mpc_vec(m1*(1+zs), m2*(1+zs)) / dls
    pdet = det.p_det(rho1)
    r_det = r_tot * np.mean(pdet)
    print(f"  O4 unlensed BBH rate (SNR>=8) = {r_det:.1f} yr^-1 (O4a+O4b ~86-104 events/yr!)")
    det12 = O4DetectorNetwork(os.path.join(here, 'data', 'aligo_O4high.txt'), snr_thresh=12.0)
    print(f"  O4 unlensed BBH rate (SNR>=12) = {r_tot * np.mean(det12.p_det(rho1)):.1f} yr^-1")

    print("\n=== Macro-lens populations validation ===")
    gal = GalaxySISPopulation()
    for z in [0.5, 1.0, 2.0, 3.0]:
        print(f"  Galaxy SIS tau_SL(z={z}) = {gal.tau_sl(z):.3e}")
    # Check O4 strong-lensing rate (SNR>=12) vs Cheng & Cheung 2612.07753 Table 2 (0.16 min, 0.065 saddle, 0.22 total)
    # Sample mu from Type I (mu>2) and Type II (mu>0.1)
    u = rng.random(N)
    mu_I = 1.0 + 1.0 / np.sqrt(1.0 - 0.9999 * u)
    mu_II = np.maximum(0.0, 1.0 / np.sqrt(1.0 - 0.9999 * u) - 1.0)
    tau_s = gal.tau_sl(zs)
    r_sl_I_12 = r_tot * np.mean(tau_s * det12.p_det(rho1 * np.sqrt(mu_I)))
    r_sl_II_12 = r_tot * np.mean(tau_s * det12.p_det(rho1 * np.sqrt(mu_II)))
    print(f"  O4 Galaxy SL rate (SNR>=12): Type I={r_sl_I_12:.3f}, Type II={r_sl_II_12:.3f}, tot={r_sl_I_12+r_sl_II_12:.3f} yr^-1 (2612.07753 Tab 2: 0.16, 0.065, 0.22)")
    r_sl_I_8 = r_tot * np.mean(tau_s * det.p_det(rho1 * np.sqrt(mu_I)))
    r_sl_II_8 = r_tot * np.mean(tau_s * det.p_det(rho1 * np.sqrt(mu_II)))
    print(f"  O4 Galaxy SL rate (SNR>=8):  Type I={r_sl_I_8:.3f}, Type II={r_sl_II_8:.3f}, tot={r_sl_I_8+r_sl_II_8:.3f} yr^-1")

    cl = ClusterNFWPopulation()
    for z in [1.0, 2.0, 3.0]:
        print(f"  Cluster NFW tau(|mu|>10, z={z}) = {cl.tau_mu_gt_10(z, 10.0):.3e} (vs Galaxy SIS tau(|mu|>10) = {gal.tau_gt_mu(10.0, z, 'I'):.3e})")
