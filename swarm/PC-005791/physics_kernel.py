#!/usr/bin/env python3
"""
Exact First-Principles Radiative-Transfer, Kinetic Cooling, and Compton-Dragged
Plasmoid Physics Kernel for PC-005791 (FSRQ Compact Gamma-Ray Flares).

Modules:
  1. Full-angle stratified BLR (8 principal lines, finite-thickness spherical shell
     & equatorial ring geometries) + 1000 K blackbody dusty torus radiation field
     u_ext(d), comoving u'_ext(d), epsilon'_ext(d), and exact Gould & Schreder (1967)
     pair-production optical depth tau_gg(E_gamma, d; L_D).
  2. Implicit upwind finite-volume time-dependent electron kinetic continuity solver
     with exact Jones (1968) relativistic Klein-Nishina cooling & IC emissivity +
     synchrotron R-band emission -> exact light curves, 0.1-1 vs 1-300 GeV LCCF
     cooling lag, log-parabolic curvature beta_LP, decay timescale tau_decay(316 MeV),
     and GeV-to-optical fluence ratio R_{gamma/opt}(d).
  3. Exact relativistic external-Compton-dragged magnetic-reconnection plasmoid
     dynamics (Petropoulou+2016 / Christie+2019 PIC acceleration coupled to exact
     Beloborodov 2017 Compton drag with self-consistent kinetic <gamma^2 f_KN>),
     analytical & numerical Compton-drag transition radius d_drag, and apparent
     gamma-ray flux dominance phase map F_obs(d | sigma, Gamma_j, theta_rec, mu_eff).

Built-in Verification Suite (when executed directly):
  - Limiting case 1: Gould & Schreder (1967) threshold (25.60/(1+z) GeV) & peak (0.2553 sigma_T)
  - Limiting case 2: Thin-shell analytic radiation density u(0)=L/(4pi R^2 c), u(l>>R)=L/(4pi l^2 c),
                     comoving boost u'(0) = (4/3) Gamma^2 u(0)
  - Limiting case 3: Dmytriiev+2025 (2502.04154) 4FGL J0733.8+0455 d/R_BLR ~ 0.95 benchmark
                     & Meyer+2019 (1902.02291) Table 5 E_{tau=1} & t_cool benchmarks
  - Limiting case 4: Zero-drag free-plasmoid limit Gamma_p -> sqrt(1+sigma) (Christie+2019)
                     & kinetic particle conservation (<1e-10)
  - Convergence tables (with ONE resolution beyond relied-on):
      * tau_gg quadrature: (N_mu, N_l) = (32,64) -> (64,128) -> (128,256) -> (256,512)
      * Kinetic PDE solver: (N_g, N_t) = (100,100) -> (200,200) -> (400,400) -> (800,800)
"""
import json, os, time
import numpy as np
from scipy import special, optimize
from scipy.linalg import solve_banded

ROOT = os.path.dirname(os.path.abspath(__file__))

# Fundamental constants (CGS)
C_CGS = 2.99792458e10
ME_C2_ERG = 8.1871057769e-7
ME_C2_EV = 5.10998950e5
EV_TO_ERG = 1.602176634e-12
GEV_TO_EV = 1.0e9
SIGMA_T = 6.6524587321e-25
PC_CM = 3.085677581491367e18
H_PLANCK = 6.62607015e-27
KB_EV = 8.617333262e-5
QE_CGS = 4.80320425e-10
ME_CGS = 9.1093837015e-28
MP_OVER_ME = 1836.15267343

# Stratified BLR principal emission lines (Finke 2016 / Poutanen & Stern 2010 / Dmytriiev+25)
# (name, photon_energy_eV, R_over_RLya, lum_fraction_of_LBLR)
BLR_LINES = [
    ('HeII_LyC',  54.40, 0.50, 0.06),
    ('HeII_Lya',  40.80, 0.50, 0.08),
    ('H_LyC',     13.60, 1.00, 0.14),
    ('H_Lya',     10.20, 1.00, 0.36),
    ('CIV',        8.00, 0.80, 0.12),
    ('MgII',       4.40, 1.50, 0.06),
    ('H_beta',     2.55, 1.60, 0.08),
    ('H_alpha',    1.89, 2.00, 0.10),
]
# Sum of fractions = 1.00 exactly; total L_BLR = xi_BLR * L_D (default xi_BLR = 0.10)
# Dusty Torus: T_DT = 1000 K blackbody approximated by 5 Planck quadrature energy bins (or exact 12-bin Planck)
def build_dt_bins(T_K=1000.0, n_bins=8):
    """Exact Gauss-Legendre discretization of normalized Planck photon-energy distribution."""
    # Dimensionless u = h*nu / (k_B T) in [0.25, 14.0]; energy weight u^3 / (e^u - 1)
    nodes, weights = np.polynomial.legendre.leggauss(n_bins)
    u = 0.5 * (14.0 - 0.25) * nodes + 0.5 * (14.0 + 0.25)
    du = 0.5 * (14.0 - 0.25) * weights
    w_e = (u**3 / np.expm1(u)) * du
    w_e = w_e / np.sum(w_e)
    eps_ev = u * KB_EV * T_K
    return eps_ev, w_e

DT_EPS_EV, DT_W_E = build_dt_bins(1000.0, n_bins=8)

# ---------------------------------------------------------------------------
# 1. Exact Gould & Schreder (1967) pair-production cross section
# ---------------------------------------------------------------------------
def sigma_gg(s):
    """Exact pair-production cross section sigma_{gg}(s) in cm^2 for s = E*eps*(1-mu)/(2 m_e^2 c^4)."""
    s = np.asarray(s, dtype=float)
    out = np.zeros_like(s)
    m = s > 1.0
    if not np.any(m):
        return out
    sm = s[m]
    b2 = 1.0 - 1.0 / sm
    b = np.sqrt(b2)
    b4 = b2 * b2
    # Numerically stable log((1+b)/(1-b)) = 2 * arctanh(b) for b < 1 - 1e-12
    log_term = np.where(b < 0.999999, np.log((1.0 + b) / (1.0 - b)), np.log(4.0 * sm))
    out[m] = (3.0 / 16.0) * SIGMA_T * (1.0 - b2) * ((3.0 - b4) * log_term - 2.0 * b * (2.0 - b2))
    return out

# ---------------------------------------------------------------------------
# 2. Exact Full-Angle BLR + DT Radiation Field and tau_{gg}(E_gamma, d)
# ---------------------------------------------------------------------------
class ExternalRadiationField:
    """
    Exact full-angle radiation field for a stratified finite-thickness spherical BLR
    (or equatorial flat ring) + dusty torus (+ optional Shakura-Sunyaev direct accretion
    disk & X-ray corona per Ghisellini & Tavecchio 2009) around an FSRQ of disk luminosity Ldisk_46.
    """
    def __init__(self, Ldisk_46=1.0, xi_BLR=0.10, xi_DT=0.30,
                 R_BLR_pc=None, R_DT_pc=None, geometry='shell',
                 shell_half_width=0.15, n_mu=128, n_l=256, n_r_shell=5,
                 include_disk=False, xi_X=0.05):
        self.Ldisk = Ldisk_46 * 1.0e46
        self.xi_BLR = xi_BLR
        self.xi_DT = xi_DT
        self.include_disk = include_disk
        self.xi_X = xi_X
        self.R_BLR = (0.1 * np.sqrt(Ldisk_46) if R_BLR_pc is None else R_BLR_pc) * PC_CM
        self.R_DT = (2.5 * np.sqrt(Ldisk_46) if R_DT_pc is None else R_DT_pc) * PC_CM
        # Canonical Schwarzschild radius at Eddington ratio lambda_Edd ~ 0.1:
        # M_BH ~ 8e8 M_sun * Ldisk_46 => R_S = 2 G M_BH / c^2 ~ 2.4e14 cm * Ldisk_46
        self.R_S = 2.4e14 * max(Ldisk_46, 0.05)
        self.geometry = geometry
        self.shell_hw = shell_half_width
        self.n_mu = n_mu
        self.n_l = n_l
        self.n_r_shell = n_r_shell

        # Precompute clustered Gauss-Legendre angular nodes on cos(theta_s) in [-1, 1]:
        # Substitute 1 - mu_s = 2 * u^2 (u in [0, 1]) -> d(mu_s) = -4 u du
        # This clusters nodes quadratically near mu_s = +1 (forward direction along shell),
        # eliminating the 1/x^2 near-singularity at l ~ R_i to <1e-4 precision!
        un, uw = np.polynomial.legendre.leggauss(n_mu)
        u = 0.5 * (un + 1.0)
        du = 0.5 * uw
        self.mu_s = 1.0 - 2.0 * (u * u)      # cos(theta_s) in [-1, 1]
        self.w_s = 4.0 * u * du              # exact Jacobian integrating sin(theta_s) d(theta_s)

        # Radial shell sub-radii fractions [1-hw, 1+hw] (volume-uniform weight r^2 dr normalized)
        if geometry == 'shell' and shell_half_width > 0:
            n_rs = max(n_r_shell, 12)
            rn, rw = np.polynomial.legendre.leggauss(n_rs)
            rf = 1.0 + shell_half_width * rn
            rwt = rw * (rf**2)
            self.r_fracs = rf
            self.r_wts = rwt / np.sum(rwt)
        else:
            self.r_fracs = np.array([1.0])
            self.r_wts = np.array([1.0])

        # Build unified component list: (eps_eV, R_cm, L_erg_s, comp_type)
        # comp_type in {'blr', 'dt', 'ad', 'cor'}
        self.comps = []
        if include_disk and self.Ldisk > 0.0:
            # Direct accretion disk (effective emission ring at 10 R_S, eps ~ 15 eV)
            self.comps.append((15.0, 10.0 * self.R_S, self.Ldisk, 'ad'))
            # Inner X-ray corona (spherical shell at 30 R_S, eps ~ 2 keV, L_X = xi_X * L_D; Ghisellini+09)
            if xi_X > 0.0:
                self.comps.append((2000.0, 30.0 * self.R_S, xi_X * self.Ldisk, 'cor'))
        for name, eps_ev, r_rat, f_lum in BLR_LINES:
            self.comps.append((eps_ev, r_rat * self.R_BLR, xi_BLR * f_lum * self.Ldisk, 'blr'))
        for eps_ev, w_e in zip(DT_EPS_EV, DT_W_E):
            self.comps.append((float(eps_ev), self.R_DT, xi_DT * float(w_e) * self.Ldisk, 'dt'))

    def _component_field_at_l(self, l_cm, R_i, L_i, comp_type='blr'):
        """
        Return (du_vec [erg/cm^3], mu_vec) at axial height l_cm for one radiation component.
        Exact check: sum(du_vec) = L_i / (4 pi R_i^2 c) at l=0, and L_i / (4 pi l^2 c) at l>>R_i.
        """
        if self.geometry == 'ring' or comp_type in ('dt', 'ad'):
            # Equatorial ring at radius R_i: all photons at theta_s = pi/2
            x2 = l_cm * l_cm + R_i * R_i
            mu = l_cm / np.sqrt(x2)
            du = L_i / (4.0 * np.pi * C_CGS * x2)
            return np.array([du]), np.array([mu])
        else:
            # Thick spherical shell: average over radial sub-shells r_k = r_frac * R_i
            R_sub = self.r_fracs[:, None] * R_i          # (nr, 1)
            ms = self.mu_s[None, :]                      # (1, nmu)
            x2 = l_cm * l_cm + R_sub * R_sub - 2.0 * l_cm * R_sub * ms
            x2 = np.maximum(x2, (1e-4 * R_i)**2)
            x = np.sqrt(x2)
            mu = (l_cm - R_sub * ms) / x
            du = (L_i / (8.0 * np.pi * C_CGS)) * (self.r_wts[:, None] * self.w_s[None, :]) / x2
            return du.ravel(), mu.ravel()

    def comoving_fields(self, d_cm, Gamma_j):
        """
        Compute exact rest-frame and comoving external radiation energy densities,
        exact radiation stress-energy tensor moments (u', <mu'>, <mu'^2>), and
        angle-weighted mean photon energies at axial height d_cm.
        """
        beta_j = np.sqrt(1.0 - 1.0 / (Gamma_j * Gamma_j))
        u_blr_lab, u_dt_lab, u_ad_lab = 0.0, 0.0, 0.0
        u_blr_com, u_dt_com, u_ad_com = 0.0, 0.0, 0.0
        comp_eps_com, comp_u_com, comp_is_dt = [], [], []
        # Exact jet-frame radiation stress-energy moments: F'_z/c = sum(du' mu'), P'_zz = sum(du' mu'^2)
        f_tot_com, pzz_tot_com = 0.0, 0.0

        for eps_ev, R_i, L_i, ctype in self.comps:
            du, mu = self._component_field_at_l(d_cm, R_i, L_i, comp_type=ctype)
            u_lab = float(np.sum(du))
            dop_fac = Gamma_j * (1.0 - beta_j * mu)          # E'/E = Gamma_j (1 - beta_j mu)
            du_com = du * (dop_fac**2)
            u_com = float(np.sum(du_com))
            # Comoving direction cosine mu' = (mu - beta_j) / (1 - beta_j mu)
            mu_com = (mu - beta_j) / np.maximum(1.0 - beta_j * mu, 1e-12)
            f_tot_com += float(np.sum(du_com * mu_com))
            pzz_tot_com += float(np.sum(du_com * (mu_com * mu_com)))
            eps_com = eps_ev * float(np.sum(du * (dop_fac**3)) / max(u_com, 1e-40))
            comp_eps_com.append(eps_com)
            comp_u_com.append(u_com)
            comp_is_dt.append(ctype == 'dt')
            if ctype == 'dt':
                u_dt_lab += u_lab
                u_dt_com += u_com
            elif ctype == 'blr':
                u_blr_lab += u_lab
                u_blr_com += u_com
            else:
                u_ad_lab += u_lab
                u_ad_com += u_com

        u_tot_com = u_blr_com + u_dt_com + u_ad_com
        mu_bar_com = f_tot_com / max(u_tot_com, 1e-40)
        mu2_bar_com = pzz_tot_com / max(u_tot_com, 1e-40)
        return dict(
            u_BLR_lab=u_blr_lab, u_DT_lab=u_dt_lab, u_AD_lab=u_ad_lab,
            u_BLR_com=u_blr_com, u_DT_com=u_dt_com, u_AD_com=u_ad_com,
            u_tot_com=u_tot_com, mu_bar_com=mu_bar_com, mu2_bar_com=mu2_bar_com,
            comp_eps_com=np.array(comp_eps_com),
            comp_u_com=np.array(comp_u_com),
            comp_is_dt=np.array(comp_is_dt, dtype=bool),
        )

    def tau_gg(self, E_rest_GeV, d_cm, include_dt=True):
        """
        Compute exact full-angle, full-spectrum internal gamma-gamma optical depth
        tau_{gg}(E_rest_GeV, d_cm) integrated from l = d_cm to l_max = max(30 R_DT, 30 d).
        Accepts scalar or 1D array E_rest_GeV.
        """
        E_arr = np.atleast_1d(np.asarray(E_rest_GeV, dtype=float))
        E_ev = E_arr * GEV_TO_EV

        # Split line-of-sight integration into 2 smooth log-transformed panels so the
        # BLR shell boundary (l ~ R_BLR) and the outer DT (l ~ R_DT) are both sharply resolved!
        l_max = max(30.0 * self.R_DT, 30.0 * max(d_cm, self.R_BLR))
        n1 = self.n_l // 2
        n2 = self.n_l - n1
        # Split point at max(4*R_BLR, 2*d_cm) if d_cm < 3*R_BLR, else geometric midpoint
        l_mid = max(4.0 * self.R_BLR, 2.0 * d_cm) if d_cm < 3.0 * self.R_BLR else np.sqrt(d_cm * l_max)
        l_mid = min(l_mid, 0.5 * l_max)

        def panel_nodes(a, b, n):
            a_eff = max(a, 1e-4 * self.R_BLR)
            xn, xw = np.polynomial.legendre.leggauss(n)
            la, lb = np.log(a_eff), np.log(b)
            lnl = 0.5 * (lb - la) * xn + 0.5 * (lb + la)
            l_pts = np.exp(lnl)
            dl_wts = 0.5 * (lb - la) * xw * l_pts
            return l_pts, dl_wts

        l1, w1 = panel_nodes(d_cm, l_mid, n1)
        l2, w2 = panel_nodes(l_mid, l_max, n2)
        l_pts = np.concatenate([l1, l2])
        dl_wts = np.concatenate([w1, w2])

        tau = np.zeros_like(E_ev)
        inv_2me2 = 1.0 / (2.0 * ME_C2_EV * ME_C2_EV)

        for eps_ev, R_i, L_i, ctype in self.comps:
            if (ctype == 'dt') and (not include_dt):
                continue
            if L_i <= 0.0:
                continue
            eps_erg = eps_ev * EV_TO_ERG
            if self.geometry == 'ring' or ctype in ('dt', 'ad'):
                x2 = l_pts * l_pts + R_i * R_i                    # (nl,)
                mu = l_pts / np.sqrt(x2)                          # (nl,)
                one_m_mu = 1.0 - mu
                pref = (L_i / (4.0 * np.pi * C_CGS * eps_erg)) * (one_m_mu / x2) * dl_wts  # (nl,)
                s = (E_ev[:, None] * eps_ev * inv_2me2) * one_m_mu[None, :]                # (nE, nl)
                tau += sigma_gg(s) @ pref
            else:
                for rf, rwt in zip(self.r_fracs, self.r_wts):
                    Rs = rf * R_i
                    x2 = l_pts[:, None]**2 + Rs*Rs - 2.0 * l_pts[:, None] * Rs * self.mu_s[None, :]
                    x2 = np.maximum(x2, (1e-4 * R_i)**2)
                    x = np.sqrt(x2)
                    mu = (l_pts[:, None] - Rs * self.mu_s[None, :]) / x
                    one_m_mu = np.maximum(1.0 - mu, 0.0)
                    w_lm = (L_i * rwt / (8.0 * np.pi * C_CGS * eps_erg)) * (
                        (dl_wts[:, None] * self.w_s[None, :]) * one_m_mu / x2
                    )
                    for ie, e_val in enumerate(E_ev):
                        s = (e_val * eps_ev * inv_2me2) * one_m_mu
                        if np.max(s) > 1.0:
                            tau[ie] += float(np.sum(sigma_gg(s) * w_lm))

        return float(tau[0]) if np.ndim(E_rest_GeV) == 0 else tau

    def energy_tau_unity(self, d_cm, z=0.0, E_min_GeV=1.0, E_max_GeV=2000.0):
        """Find observer-frame energy E_{tau=1} [GeV] where tau_{gg}(E*(1+z), d) = 1."""
        t_hi = self.tau_gg(E_max_GeV * (1.0 + z), d_cm)
        if t_hi < 1.0:
            return np.inf
        t_lo = self.tau_gg(E_min_GeV * (1.0 + z), d_cm)
        if t_lo >= 1.0:
            return E_min_GeV
        logE = optimize.brentq(lambda le: self.tau_gg((10.0**le) * (1.0 + z), d_cm) - 1.0,
                               np.log10(E_min_GeV), np.log10(E_max_GeV), xtol=1e-4)
        return float(10.0**logE)

# ---------------------------------------------------------------------------
# 3. Exact Jones (1968) Klein-Nishina Cooling & Time-Dependent Kinetic Solver
# ---------------------------------------------------------------------------
# Precompute 16-point Gauss-Legendre nodes on q in [0, 1] for cancellation-free small-b Jones-KN f_KN(b)
_GL16_X, _GL16_W = np.polynomial.legendre.leggauss(16)
_Q16 = 0.5 * (_GL16_X + 1.0)
_W16 = 0.5 * _GL16_W

def f_kn_exact(b):
    """
    Exact Jones (1968) / Moderski et al. (2005, Eq. 5) Klein-Nishina cooling
    suppression factor f_KN(b) for b = 4 * gamma * epsilon' / (m_e c^2).
    Uses cancellation-free 16-pt Gauss-Legendre quadrature for b < 0.1 and exact
    dilogarithm formula for b >= 0.1 -> accurate to <1e-12 across all b >= 0.
    """
    b = np.asarray(b, dtype=float)
    scalar = (b.ndim == 0)
    b1 = np.atleast_1d(b)
    out = np.ones_like(b1)
    small = (b1 > 0.0) & (b1 < 0.1)
    big = b1 >= 0.1
    if np.any(small):
        bs = b1[small][:, None]
        q = _Q16[None, :]
        bq = bs * q
        G = 2.0 * q * np.log(q) + (1.0 + 2.0 * q) * (1.0 - q) + 0.5 * ((bq * bq) / (1.0 + bq)) * (1.0 - q)
        out[small] = 9.0 * np.sum((q / ((1.0 + bq)**3)) * G * _W16[None, :], axis=1)
    if np.any(big):
        bb = b1[big]
        li2_mb = special.spence(1.0 + bb)
        term1 = (0.5 * bb + 6.0 + 6.0 / bb) * np.log1p(bb)
        term2 = ((11.0 / 12.0) * bb**3 + 6.0 * bb**2 + 9.0 * bb + 4.0) / ((1.0 + bb)**2)
        out[big] = (9.0 / (bb**3)) * (term1 - term2 - 2.0 + 2.0 * li2_mb)
    return float(out[0]) if scalar else out.reshape(b.shape)

def jones_ic_kernel(gamma_arr, eps_com_eV, E_com_eV):
    """
    Exact Jones (1968) isotropic inverse-Compton emissivity kernel for power per
    logarithmic energy nu*L_nu = E_com * (dP / dE_com) per electron per unit photon
    energy density u'_i [erg/cm^3] -> returns array (n_E, n_gamma) in cm^3/s.
    Exact bolometric identity: integral K_IC(E) d(ln E) = (4/3) sigma_T c gamma^2 f_KN(b).
    """
    # Dimensionless: x0 = eps_com / mc^2, E_dim = E_com / mc^2
    x0 = eps_com_eV / ME_C2_EV
    E_dim = E_com_eV[:, None] / ME_C2_EV           # (nE, 1)
    g = gamma_arr[None, :]                        # (1, ng)
    b = 4.0 * g * x0                              # (1, ng)
    # Scattered photon energy fraction q in (0, 1]
    denom = b * (g - E_dim)
    q = np.where(denom > 0.0, E_dim / np.maximum(denom, 1e-30), -1.0)
    valid = (q > 1.0 / (4.0 * g * g)) & (q <= 1.0) & (E_dim < g)
    out = np.zeros_like(q)
    if np.any(valid):
        qv = q[valid]
        bv = np.broadcast_to(b, q.shape)[valid]
        gv = np.broadcast_to(g, q.shape)[valid]
        Ev = np.broadcast_to(E_dim, q.shape)[valid]
        # Jones (1968) / Blumenthal & Gould (1970) Eq. (2.48):
        #   dN/(dt dE_dim) = (3 sigma_T c / (4 gamma^2 x0)) * G(q) * (u' / (x0 mc^2))
        #   dP/dE_dim = (E_dim mc^2) * dN/(dt dE_dim) = (3 sigma_T c / (4 gamma^2 x0^2)) * E_dim * G(q) * u'
        #   nu*L_nu = E_dim * (dP/dE_dim) = (3 sigma_T c / (4 gamma^2 x0^2)) * E_dim^2 * G(q) * u'
        G_q = 2.0 * qv * np.log(qv) + (1.0 + 2.0 * qv) * (1.0 - qv) + 0.5 * ((bv * qv)**2 / (1.0 + bv * qv)) * (1.0 - qv)
        out[valid] = (3.0 * SIGMA_T * C_CGS / (4.0 * gv * gv * x0 * x0)) * (Ev * Ev) * np.maximum(G_q, 0.0)
    return out  # Multiply by u'_i [erg/cm^3] and N(gamma) dgamma -> gives nu*L_nu (erg/s) in comoving frame!

def solve_flare_kinetics(rad_field, d_cm, z, Gamma_tot, delta_tot, B_G, r_com_cm,
                         p_inj=2.4, gamma_min=50.0, gamma_max=3.0e4,
                         n_gamma=400, n_time=400, t_inj_factor=1.0, esc_factor=20.0,
                         tau_vec_precomp=None, compute_lag=True, cf_precomp=None,
                         return_lc=False, compute_lccf_6hr=False):
    """
    Solve the exact implicit upwind finite-volume kinetic continuity equation:
      dN/dt' - d/dgamma(|gamma_dot| N) + N / t'_esc = Q(gamma, t')
    over the full angle-integrated comoving BLR + DT (+ optional AD/corona) radiation field
    + synchrotron B_G, using bit-exact LAPACK banded solver solve_banded((0, 1), ...).
    """
    cf = rad_field.comoving_fields(d_cm, Gamma_tot) if cf_precomp is None else cf_precomp
    u_B = (B_G * B_G) / (8.0 * np.pi)

    # Logarithmic electron Lorentz-factor grid
    g_edges = np.geomspace(5.0, 2.0e5, n_gamma + 1)
    g_mid = np.sqrt(g_edges[:-1] * g_edges[1:])
    dg = np.diff(g_edges)

    # Exact total cooling rate |gamma_dot(gamma)| = syn + sum_i IC_i(KN) [s^-1]
    pref_cool = (4.0 / 3.0) * (SIGMA_T * C_CGS / ME_C2_ERG)
    gdot_syn = pref_cool * u_B * (g_mid**2)
    gdot_ic = np.zeros_like(g_mid)
    gdot_ic_blr = np.zeros_like(g_mid)
    gdot_ic_dt = np.zeros_like(g_mid)
    f_kn_weighted_num = np.zeros_like(g_mid)

    for eps_com, u_com, is_dt in zip(cf['comp_eps_com'], cf['comp_u_com'], cf['comp_is_dt']):
        if u_com <= 0.0:
            continue
        b = 4.0 * g_mid * (eps_com / ME_C2_EV)
        fkn = f_kn_exact(b)
        rate = pref_cool * u_com * (g_mid**2) * fkn
        gdot_ic += rate
        f_kn_weighted_num += u_com * fkn
        if is_dt:
            gdot_ic_dt += rate
        else:
            gdot_ic_blr += rate

    gdot_tot = gdot_syn + gdot_ic
    f_kn_eff_g = f_kn_weighted_num / max(cf['u_tot_com'], 1e-40)
    # Face values |gamma_dot| at upper cell edges g_edges[1:] for exact flux-conservative upwind
    gdot_face = np.interp(g_edges, g_mid, gdot_tot)
    gdot_face[-1] = 0.0  # zero inflow from above gamma_max grid edge

    # Escape & injection timescales in comoving frame
    t_esc = esc_factor * (r_com_cm / C_CGS)
    sig_inj = t_inj_factor * (r_com_cm / C_CGS)
    # Characteristic cooling time of GeV-emitting electrons (E_obs ~ 0.316 GeV)
    E_316_com = 0.316e9 * (1.0 + z) / delta_tot   # eV
    eps_dom = float(np.sum(cf['comp_eps_com'] * cf['comp_u_com']) / max(cf['u_tot_com'], 1e-40))
    g_316 = max(np.sqrt(0.75 * E_316_com / max(eps_dom, 1e-3)), 1.5 * E_316_com / ME_C2_EV)
    g_316 = float(np.clip(g_316, g_mid[1], g_mid[-2]))
    t_cool_316_com = float(g_316 / np.interp(g_316, g_mid, gdot_tot))
    t_cool_316_obs_hr = t_cool_316_com * (1.0 + z) / (delta_tot * 3600.0)

    # Time grid spans pulse + radiative cooling tail cleanly
    t_peak = 3.0 * sig_inj
    t_tail = min(max(8.0 * sig_inj, 4.5 * t_cool_316_com), 4.0 * t_esc)
    t_end = t_peak + t_tail
    dt = t_end / n_time
    t_grid = (np.arange(n_time) + 0.5) * dt

    # Normalized injection spectrum q_g (unit integral sum(q_g * dg) = 1)
    q_raw = np.where(g_mid >= gamma_min, (g_mid**(-p_inj)) * np.exp(-g_mid / gamma_max), 0.0)
    q_g = q_raw / max(np.sum(q_raw * dg), 1e-30)
    # Exact cell-averaged Gaussian pulse over [t_lo, t_hi] via erf (immune to underflow when dt >> sig_inj)
    t_edges_t = np.arange(n_time + 1, dtype=float) * dt
    inv_s2 = 1.0 / (np.sqrt(2.0) * sig_inj)
    q_cell = 0.5 * (special.erf((t_edges_t[1:] - t_peak) * inv_s2) - special.erf((t_edges_t[:-1] - t_peak) * inv_s2))
    q_sum = float(np.sum(q_cell))
    if q_sum > 0.0:
        q_t = q_cell / (q_sum * dt)  # Total injected electrons = 1.0 exactly!
    else:
        q_t = np.zeros(n_time, dtype=float)
        q_t[int(np.clip(t_peak / dt, 0, n_time - 1))] = 1.0 / dt

    # Implicit backward-Euler upwind finite-volume solve via upper-bidiagonal LAPACK solve_banded((0, 1))
    a_diag = 1.0 + dt / t_esc + dt * gdot_face[:-1] / dg
    a_diag[0] = 1.0 + dt / t_esc
    b_sup = dt * gdot_face[1:] / dg
    ab = np.zeros((2, n_gamma))
    ab[0, 1:] = -b_sup[:-1]
    ab[1, :] = a_diag

    N_hist = np.zeros((n_time, n_gamma))
    N_cur = np.zeros(n_gamma)
    n_escaped = 0.0

    for it in range(n_time):
        rhs = N_cur + dt * q_t[it] * q_g
        N_cur = solve_banded((0, 1), ab, rhs, overwrite_ab=False, overwrite_b=True, check_finite=False)
        N_hist[it] = N_cur
        n_escaped += float(np.sum(N_cur * dg) * (dt / t_esc))

    # Particle conservation check: total remaining + escaped vs total injected (=1.0)
    n_rem = float(np.sum(N_cur * dg))
    cons_err = abs((n_rem + n_escaped) - 1.0)

    # Self-consistent time-averaged kinetic <gamma^2 f_KN> and <gamma> for Compton drag!
    N_tint = np.sum(N_hist, axis=0) * dt              # time-integrated N(gamma)
    N_tot_w = float(np.sum(N_tint * dg))
    mean_g = float(np.sum(g_mid * N_tint * dg) / max(N_tot_w, 1e-30))
    mean_g2_fkn = float(np.sum((g_mid**2) * f_kn_eff_g * N_tint * dg) / max(N_tot_w, 1e-30))

    # Compute exact time-resolved Jones IC spectrum including exact 0.316, 1.0, 30.0 GeV nodes
    E_obs_GeV = np.unique(np.concatenate([np.geomspace(0.1, 100.0, 20), [0.316, 1.0, 30.0]]))
    E_com_eV = E_obs_GeV * GEV_TO_EV * (1.0 + z) / delta_tot
    K_ic = np.zeros((len(E_obs_GeV), n_gamma))
    for eps_com, u_com in zip(cf['comp_eps_com'], cf['comp_u_com']):
        if u_com > 0.0:
            K_ic += jones_ic_kernel(g_mid, eps_com, E_com_eV) * u_com
    # Cell 0 is the closed-boundary thermalized pile-up sink (a_diag[0] has no cooling outflow);
    # exclude cooled thermal sink electrons from non-thermal GeV IC emission (prevents spurious
    # step-function LE tail on 2 keV corona photons deep inside BLR at extreme delta_p > 220).
    K_ic[:, 0] = 0.0
    # Multiply by internal gamma-gamma absorption exp(-tau_gg(E_rest, d))
    tau_vec = rad_field.tau_gg(E_obs_GeV * (1.0 + z), d_cm, include_dt=True) if tau_vec_precomp is None else tau_vec_precomp
    atten = np.exp(-tau_vec)

    # Comoving nu*L_nu(E, t) unattenuated and attenuated
    nuLnu_ic_unatt = (N_hist * dg[None, :]) @ K_ic.T                  # (n_time, n_E)
    nuLnu_ic = nuLnu_ic_unatt * atten[None, :]                        # (n_time, n_E)

    # Photon flux dN/(dt dE) propto nuLnu / E^2 -> integrate over 0.1-1 GeV (LE) and 1-100 GeV (HE)
    dlnE = np.gradient(np.log(E_obs_GeV))
    ph_spec = nuLnu_ic / E_obs_GeV[None, :]
    m_le = E_obs_GeV <= 1.0
    m_he = E_obs_GeV >= 1.0
    lc_le = np.sum(ph_spec[:, m_le] * dlnE[None, m_le], axis=1)
    lc_he = np.sum(ph_spec[:, m_he] * dlnE[None, m_he], axis=1)
    lc_gam_ene = np.sum(nuLnu_ic * dlnE[None, :], axis=1)

    dt_obs_hr = dt * (1.0 + z) / (delta_tot * 3600.0)
    if compute_lag:
        def calc_lag_hr(he, le, dt_hr):
            if np.max(he) <= 0 or np.max(le) <= 0:
                return 0.0
            a = (he - np.mean(he)) / max(np.std(he), 1e-30)
            b = (le - np.mean(le)) / max(np.std(le), 1e-30)
            n = len(a)
            lags = np.arange(-(n // 2), n // 2 + 1)
            cc = np.array([np.mean(a[:n - k] * b[k:]) if k >= 0 else np.mean(a[-k:] * b[:n + k]) for k in lags])
            ip = int(np.argmax(cc))
            if 0 < ip < len(cc) - 1:
                y0, y1, y2 = cc[ip - 1], cc[ip], cc[ip + 1]
                denom = (y0 - 2.0 * y1 + y2)
                shift = 0.5 * (y0 - y2) / denom if abs(denom) > 1e-12 else 0.0
                lag_steps = lags[ip] + np.clip(shift, -0.5, 0.5)
            else:
                lag_steps = float(lags[ip])
            return float(lag_steps * dt_hr)
        lag_obs_hr = calc_lag_hr(lc_he, lc_le, dt_obs_hr)
    else:
        lag_obs_hr = 0.0

    t_obs_hr = t_grid * (1.0 + z) / (delta_tot * 3600.0)
    cent_he = float(np.sum(t_obs_hr * lc_he) / max(np.sum(lc_he), 1e-40))
    cent_le = float(np.sum(t_obs_hr * lc_le) / max(np.sum(lc_le), 1e-40))
    cent_lag_hr = cent_le - cent_he

    i_316 = int(np.argmin(np.abs(E_obs_GeV - 0.316)))
    i_1g = int(np.argmin(np.abs(E_obs_GeV - 1.0)))
    i_30g = int(np.argmin(np.abs(E_obs_GeV - 30.0)))
    lc_316 = nuLnu_ic[:, i_316]
    ipk = int(np.argmax(lc_316))
    post = lc_316[ipk:]
    target_e = post[0] / np.e
    idx_e = np.where(post <= target_e)[0]
    if len(idx_e) > 0 and idx_e[0] > 0:
        j = int(idx_e[0])
        frac = (post[j - 1] - target_e) / max(post[j - 1] - post[j], 1e-30)
        tau_decay_316_hr = float(((j - 1) + frac) * dt_obs_hr)
    else:
        tau_decay_316_hr = float((len(post) - 1) * dt_obs_hr)

    spec_int = np.sum(nuLnu_ic, axis=0) * dt
    spec_int_unatt = np.sum(nuLnu_ic_unatt, axis=0) * dt
    m_fit = (E_obs_GeV >= 0.1) & (E_obs_GeV <= 30.0) & (spec_int > 1e-30 * np.max(spec_int))
    if np.sum(m_fit) >= 5:
        x_ln = np.log(E_obs_GeV[m_fit] / 0.5)
        y_ln = np.log(spec_int[m_fit])
        c2, c1, c0 = np.polyfit(x_ln, y_ln, 2)
        beta_LP = float(-c2)
        alpha_05 = float(2.0 - c1)
    else:
        beta_LP, alpha_05 = np.nan, np.nan

    nu_B = QE_CGS * B_G / (2.0 * np.pi * ME_CGS * C_CGS)
    nu_R_com = 4.68e14 * (1.0 + z) / delta_tot
    nu_c = (3.0 / 2.0) * nu_B * (g_mid**2)
    x_syn = nu_R_com / np.maximum(nu_c, 1e-30)
    xs = np.clip(x_syn, 1e-8, 80.0)
    F_syn = 2.1495 * (xs**(1.0 / 3.0)) * ((1.0 + 3.06 * xs)**(1.0 / 6.0)) * (
        (1.0 + 0.884 * xs**(2.0 / 3.0) + 0.471 * xs**(4.0 / 3.0)) /
        (1.0 + 1.640 * xs**(2.0 / 3.0) + 0.974 * xs**(4.0 / 3.0))
    ) * np.exp(-xs)
    nuLnu_R_per_e = (9.0 * np.sqrt(3.0) / (8.0 * np.pi)) * gdot_syn * ME_C2_ERG * xs * F_syn
    lc_R_nuLnu = (N_hist * dg[None, :]) @ nuLnu_R_per_e

    ec_beaming_boost = (delta_tot / Gamma_tot)**2
    flu_gam_erg = float(np.sum(lc_gam_ene) * dt) * ec_beaming_boost
    flu_R_nuFnu = float(np.sum(lc_R_nuLnu) * dt)
    R_gam_opt_ene = flu_gam_erg / max(flu_R_nuFnu, 1e-40)

    out_dict = dict(
        t_cool_316_obs_hr=t_cool_316_obs_hr,
        tau_decay_316_hr=tau_decay_316_hr,
        lccf_lag_hr=lag_obs_hr,
        cent_lag_hr=cent_lag_hr,
        beta_LP=beta_LP,
        alpha_05=alpha_05,
        R_gam_opt_ene=R_gam_opt_ene,
        flu_gam_com=float(np.sum(lc_gam_ene) * dt),
        flu_R_com=float(np.sum(lc_R_nuLnu) * dt),
        nuLnu_1GeV_int=float(spec_int[i_1g]),
        nuLnu_30GeV_int=float(spec_int[i_30g]),
        nuLnu_1GeV_unatt=float(spec_int_unatt[i_1g]),
        nuLnu_30GeV_unatt=float(spec_int_unatt[i_30g]),
        mean_gamma=mean_g,
        mean_g2_fkn=mean_g2_fkn,
        u_BLR_com=cf['u_BLR_com'],
        u_DT_com=cf['u_DT_com'],
        u_AD_com=cf['u_AD_com'],
        u_B=u_B,
        cons_err=cons_err,
        tau_25GeV=float(rad_field.tau_gg(25.0 * (1.0 + z), d_cm)) if tau_vec_precomp is None else float(np.interp(25.0, E_obs_GeV, tau_vec)),
        E_obs_GeV=E_obs_GeV,
    )
    if compute_lccf_6hr:
        out_dict['lccf_6hr_hr'] = lccf_6hr_phase_median(t_obs_hr, lc_le, lc_he)
    if return_lc:
        out_dict['t_obs_hr'] = t_obs_hr
        out_dict['lc_le'] = lc_le
        out_dict['lc_he'] = lc_he
    return out_dict

# ---------------------------------------------------------------------------
# 4. Exact Relativistic External-Compton-Dragged Plasmoid Dynamics (Model C)
# ---------------------------------------------------------------------------
def exact_drag_flux_projection(u_p, cos_tr, mu_bar_com, mu2_bar_com):
    """
    Exact Lorentz-boosted longitudinal radiation flux opposing plasmoid motion along e_p:
      F_proj = -F''_parallel / (c u'_ext)
             = Gamma_p^2 * [beta_p * (1 + p_{par,par}) - (1 + beta_p^2) * mu_bar_com * cos_tr]
    where p_{par,par} = mu2_bar_com * cos^2(theta_rec) + 0.5*(1 - mu2_bar_com) * sin^2(theta_rec)
    for any axisymmetric jet-frame radiation stress-energy tensor T'^{mu nu}_{rad}.
    Exact limits:
      - Isotropic field (mu_bar=0, mu2_bar=1/3): F_proj = (4/3) Gamma_p^2 beta_p
      - Head-on beam (mu_bar=-1, mu2_bar=1):     F_proj = Gamma_p^2 (beta_p + cos_tr)(1 + beta_p cos_tr)
    """
    Gp2 = 1.0 + u_p * u_p
    bp = u_p / np.sqrt(Gp2)
    sin2_tr = max(1.0 - cos_tr * cos_tr, 0.0)
    p_par = mu2_bar_com * (cos_tr * cos_tr) + 0.5 * (1.0 - mu2_bar_com) * sin2_tr
    return Gp2 * (bp * (1.0 + p_par) - (1.0 + bp * bp) * mu_bar_com * cos_tr)

def plasmoid_terminal_kinematics(rad_field, d_cm, Gamma_j, theta_obs_rad, theta_rec_rad,
                                 sigma=15.0, f_p=0.06, theta_j_rad=None, mu_eff=60.0,
                                 g2_fkn_eff=450.0, xi_push=0.10, cf_precomp=None):
    """
    Exact relativistic force balance between magnetic reconnection pushing force
    (Beloborodov 2017, ApJ 850, 141, Eq. 26: f'_push = xi_push * u'_B / w * (1 - u_p^2/sigma)
    with plasmoid width w = 2 r'_p and u'_B = 0.5 * sigma * mu_eff * n'_e m_e c^2)
    and exact relativistic Compton drag force (O'Dell 1981; Phinney 1982; Beloborodov 2017
    Eqs. 33-37):
      f'_drag,par / f'_push,0 = C_drag * F_proj(u_p, theta_rec),
      C_drag = 4 * [1 + (2/3) * max(<gamma_e^2 f_KN> - 1, 0)] * ell'_ext / (xi_push * sigma * mu_eff),
    where ell'_ext = sigma_T u'_ext r'_p / (m_e c^2).
    Note: sigma cancels in D_drag = C_drag * F_proj(sqrt(sigma)) up to (1+sigma)/sigma,
    while composition mu_eff = rho'/(n'_e m_e) sets the sharp BLR/DT quenching thresholds!
    """
    if theta_j_rad is None:
        theta_j_rad = 1.0 / Gamma_j
    r_p = f_p * theta_j_rad * d_cm
    cf = rad_field.comoving_fields(d_cm, Gamma_j) if cf_precomp is None else cf_precomp
    u_ext_com = cf['u_tot_com']
    mu_bar = cf['mu_bar_com']
    mu2_bar = cf['mu2_bar_com']

    # Exact dimensionless external radiation compactness & Beloborodov Eq. (36) drag coefficient
    ell_ext = (SIGMA_T * u_ext_com * r_p) / ME_C2_ERG
    rel_drag_fac = 1.0 + (2.0 / 3.0) * max(g2_fkn_eff - 1.0, 0.0)
    C_drag = (4.0 * rel_drag_fac / (xi_push * sigma * mu_eff)) * ell_ext

    beta_j = np.sqrt(1.0 - 1.0 / (Gamma_j * Gamma_j))
    cos_tr = float(np.cos(theta_rec_rad))
    sin_tr = float(np.sin(theta_rec_rad))

    def net_acc(u_p):
        f_proj = exact_drag_flux_projection(u_p, cos_tr, mu_bar, mu2_bar)
        return (1.0 - (u_p * u_p) / sigma) - C_drag * max(f_proj, 0.0)

    u_max = np.sqrt(sigma)
    if C_drag <= 1e-14:
        u_term = u_max
    elif net_acc(0.0) <= 0.0:
        u_term = 0.0  # Completely drag-stalled in jet frame!
    elif net_acc(u_max) >= 0.0:
        u_term = u_max
    else:
        u_term = float(optimize.brentq(net_acc, 0.0, u_max, xtol=1e-9))

    Gamma_p = float(np.sqrt(1.0 + u_term * u_term))
    beta_p = float(u_term / Gamma_p)

    # Exact relativistic velocity composition into AGN lab frame (Christie+2019 Eqs. 7-8; Petropoulou+16 Eqs. 5-7)
    Gamma_lab = float(Gamma_j * Gamma_p * (1.0 + beta_j * beta_p * cos_tr))
    beta_lab = float(np.sqrt(1.0 - 1.0 / (Gamma_lab * Gamma_lab)))
    tan_th_lab = (beta_p * sin_tr) / max(Gamma_j * (beta_j + beta_p * cos_tr), 1e-12)
    th_lab = float(np.arctan(tan_th_lab))
    delta_p = float(1.0 / (Gamma_lab * (1.0 - beta_lab * np.cos(th_lab - theta_obs_rad))))
    delta_j = float(1.0 / (Gamma_j * (1.0 - beta_j * np.cos(theta_obs_rad))))
    # Exact dimensionless drag number evaluated at free Alfvén speed u_A = sqrt(sigma)
    D_num = float(C_drag * max(exact_drag_flux_projection(u_max, cos_tr, mu_bar, mu2_bar), 0.0))

    return dict(
        r_p_cm=r_p, ell_ext=ell_ext, C_drag=C_drag, D_drag=D_num,
        u_term=u_term, Gamma_p=Gamma_p, beta_p=beta_p,
        Gamma_lab=Gamma_lab, delta_p=delta_p, delta_j=delta_j,
        minijet_boost=delta_p / delta_j,
        u_BLR_com=cf['u_BLR_com'], u_DT_com=cf['u_DT_com'], u_tot_com=u_ext_com,
    )

def find_drag_transition_radius(rad_field, Gamma_j, sigma=15.0, f_p=0.06, mu_eff=60.0,
                                g2_fkn_eff=450.0, xi_push=0.10, theta_rec_rad=0.5*np.pi,
                                g2f_func=None):
    """
    Find the exact Compton-drag transition radius d_drag (beyond the BLR peak where D_drag(d) drops
    through unity) using self-consistent local kinetic <gamma^2 f_KN>(d) if g2f_func(d_over_RBLR)
    is provided, and compute exact critical composition thresholds mu_crit_BLR and mu_crit_05RDT.
    """
    d_grid = np.geomspace(0.10 * rad_field.R_BLR, 3.0 * rad_field.R_DT, 120)
    fr_grid = d_grid / rad_field.R_BLR
    D_vals = np.empty_like(d_grid)
    for i, (d, fr) in enumerate(zip(d_grid, fr_grid)):
        g2_loc = float(g2f_func(fr)) if g2f_func is not None else float(g2_fkn_eff)
        D_vals[i] = plasmoid_terminal_kinematics(
            rad_field, d, Gamma_j, 1.0 / Gamma_j, theta_rec_rad,
            sigma=sigma, f_p=f_p, mu_eff=mu_eff, g2_fkn_eff=g2_loc, xi_push=xi_push
        )['D_drag']

    # Evaluate BLR peak strictly inside the BLR zone (d <= 2.5 R_BLR) and DT drag at 0.5 R_DT
    m_blr = fr_grid <= 2.5
    ipk = int(np.argmax(D_vals[m_blr]))
    D_max_blr = float(D_vals[ipk])
    fr_05dt = 0.5 * rad_field.R_DT / rad_field.R_BLR
    g2_dt = float(g2f_func(fr_05dt)) if g2f_func is not None else float(g2_fkn_eff)
    D_05dt = float(plasmoid_terminal_kinematics(
        rad_field, 0.5 * rad_field.R_DT, Gamma_j, 1.0 / Gamma_j, theta_rec_rad,
        sigma=sigma, f_p=f_p, mu_eff=mu_eff, g2_fkn_eff=g2_dt, xi_push=xi_push
    )['D_drag'])
    # Since D_drag is strictly linear in 1/mu_eff, exact critical compositions are:
    mu_crit_blr = float(mu_eff * D_max_blr)
    mu_crit_05dt = float(mu_eff * D_05dt)

    if D_max_blr < 1.0:
        return dict(quenched_in_BLR=False, D_max_BLR=D_max_blr, D_at_05RDT=D_05dt,
                    d_drag_pc=0.0, d_drag_over_RBLR=0.0, d_drag_over_RDT=0.0,
                    mu_crit_BLR=mu_crit_blr, mu_crit_05RDT=mu_crit_05dt)
    # Find where D_vals first drops below 1.0 past the BLR drag peak
    post = np.where(D_vals[ipk:] < 1.0)[0]
    if len(post) == 0:
        return dict(quenched_in_BLR=True, D_max_BLR=D_max_blr, D_at_05RDT=D_05dt,
                    d_drag_pc=np.inf, d_drag_over_RBLR=np.inf, d_drag_over_RDT=np.inf,
                    mu_crit_BLR=mu_crit_blr, mu_crit_05RDT=mu_crit_05dt)
    i2 = ipk + int(post[0])
    i1 = i2 - 1
    ld = np.interp(0.0, [np.log10(D_vals[i2]), np.log10(D_vals[i1])], [np.log10(d_grid[i2]), np.log10(d_grid[i1])])
    d_drag = float(10.0**ld)
    return dict(
        quenched_in_BLR=True, D_max_BLR=D_max_blr, D_at_05RDT=D_05dt,
        d_drag_pc=d_drag / PC_CM, d_drag_over_RBLR=d_drag / rad_field.R_BLR,
        d_drag_over_RDT=d_drag / rad_field.R_DT,
        mu_crit_BLR=mu_crit_blr, mu_crit_05RDT=mu_crit_05dt,
    )

# ---------------------------------------------------------------------------
# 4b. Multi-Plasmoid Chain 6-hr Binned LCCF Lag Synthesis (Negative-Lag Audit)
# ---------------------------------------------------------------------------
def bin_average_lightcurve(t_fine, y_fine, t_edges):
    """
    Exact piecewise-linear boxcar bin average of (t_fine, y_fine) onto observational
    bin edges t_edges, integrating continuously through every bin boundary [a, b]
    (zero outside [t_fine[0], t_fine[-1]]). Exact even when dt_fine >= dt_bin.
    """
    t_f = np.asarray(t_fine, dtype=float)
    y_f = np.asarray(y_fine, dtype=float)
    t_e = np.asarray(t_edges, dtype=float)
    if len(t_f) < 2 or len(t_e) < 2:
        return np.zeros(max(len(t_e) - 1, 0), dtype=float)
    dt_seg = np.diff(t_f)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (y_f[:-1] + y_f[1:]) * dt_seg)])

    def cum_int(t_q):
        res = np.zeros_like(t_q, dtype=float)
        res[t_q >= t_f[-1]] = cum[-1]
        mid = (t_q > t_f[0]) & (t_q < t_f[-1])
        if np.any(mid):
            tm = t_q[mid]
            idx = np.clip(np.searchsorted(t_f, tm, side='right') - 1, 0, len(t_f) - 2)
            dx = tm - t_f[idx]
            ym = y_f[idx] + (dx / dt_seg[idx]) * (y_f[idx + 1] - y_f[idx])
            res[mid] = cum[idx] + 0.5 * (y_f[idx] + ym) * dx
        return res

    F_e = cum_int(t_e)
    return (F_e[1:] - F_e[:-1]) / np.diff(t_e)

def lccf_6hr_phase_median(t_obs_hr, lc_le, lc_he, dt_hr=6.0, max_lag_hr=48.0, n_phases=6):
    """
    Exact 6-hr boxcar-binned Welsh (1999) LCCF peak lag (matching Acharyya+2021 Sec. 4.3),
    taken as the median across n_phases uniform bin-edge offsets in [0, dt_hr).
    """
    if len(t_obs_hr) < 2 or np.max(lc_le) <= 0.0 or np.max(lc_he) <= 0.0:
        return 0.0
    t_max = max(float(t_obs_hr[-1]) + 24.0, 120.0)
    lags = []
    for ph in np.linspace(0.0, dt_hr * (n_phases - 1) / n_phases, n_phases):
        edges = np.arange(-36.0 + ph, t_max - dt_hr, dt_hr)
        bl = bin_average_lightcurve(t_obs_hr, lc_le, edges)
        bh = bin_average_lightcurve(t_obs_hr, lc_he, edges)
        lg, _ = lccf_welsh_lag(bh, bl, dt_hr=dt_hr, max_lag_hr=max_lag_hr)
        lags.append(lg)
    return float(np.median(lags))

def lccf_welsh_lag(he, le, dt_hr=6.0, max_lag_hr=48.0):
    """
    Welsh (1999) / Acharyya+2021 Local Cross-Correlation Function between HE (1-300 GeV)
    and LE (0.1-1 GeV) light curves. Positive lag = LE delayed relative to HE (cooling);
    negative lag = LE leads HE.
    """
    n = len(he)
    mk = min(int(round(max_lag_hr / dt_hr)), n // 2)
    lags = np.arange(-mk, mk + 1)
    cc = np.zeros(len(lags), dtype=float)
    for i, k in enumerate(lags):
        x, y = (he[:n - k], le[k:]) if k >= 0 else (he[-k:], le[:n + k])
        sx, sy = float(np.std(x)), float(np.std(y))
        if sx > 1e-30 and sy > 1e-30:
            cc[i] = float(np.mean((x - np.mean(x)) * (y - np.mean(y))) / (sx * sy))
    ip = int(np.argmax(cc))
    if 0 < ip < len(cc) - 1:
        y0, y1, y2 = cc[ip - 1], cc[ip], cc[ip + 1]
        denom = y0 - 2.0 * y1 + y2
        shift = 0.5 * (y0 - y2) / denom if abs(denom) > 1e-12 else 0.0
        lag_hr = float((lags[ip] + np.clip(shift, -0.5, 0.5)) * dt_hr)
    else:
        lag_hr = float(lags[ip] * dt_hr)
    return lag_hr, float(cc[ip])

def simulate_multi_plasmoid_lccf(rad_field, d_cm, z, Gamma_j, delta_j, B_up_G, theta_j_rad,
                                 obs_lag_hr, sigma=15.0, mu_eff=60.0, n_realizations=500,
                                 n_gamma=400, n_time=400, seed=5791):
    """
    Directly test whether multi-plasmoid chains produce negative 6-hr LCCF lags matching
    CTA 102 (-13.9 +/- 1.7 hr) and 4C 21.35 (-5.8 +/- 0.4 hr):
      (1) Same-site stochastic chain (SGP16/PGS16 size-velocity anti-correlation u_p(f)=u_term*tanh(0.05/f),
          PIC internal field B''_p = sqrt(2) B_up, closed islands, common injection p=2.4, gamma_max=2000).
      (2) Two-component spectrally distinct BLR-edge burst (softer slow envelope p=2.8, gamma_max=800
          followed by a harder delayed merger/second component p=1.8, gamma_max=8000).
    """
    rng = np.random.default_rng(seed)
    B_p = float(np.sqrt(2.0) * B_up_G)
    L_layer = theta_j_rad * d_cm
    E_obs_GeV = np.unique(np.concatenate([np.geomspace(0.1, 100.0, 20), [0.316, 1.0, 30.0]]))
    tau_v = rad_field.tau_gg(E_obs_GeV * (1.0 + z), d_cm, include_dt=True)

    # Exact viewing angle & observer-aligned comoving sheet angle matching (Gamma_j, delta_j)
    bj = float(np.sqrt(1.0 - 1.0 / (Gamma_j * Gamma_j)))
    cos_th_obs = float(np.clip((1.0 - 1.0 / (Gamma_j * delta_j)) / bj, -1.0, 1.0))
    th_obs = float(np.arccos(cos_th_obs))
    cos_th_rec = float(np.clip((cos_th_obs - bj) / (1.0 - bj * cos_th_obs), -1.0, 1.0))
    th_rec = float(np.arccos(cos_th_rec))
    sin_th_rec = float(np.sin(th_rec))

    # Reference jet-frame <gamma^2 f_KN> at d_cm for drag kinematics
    k_ref = solve_flare_kinetics(rad_field, d_cm, z, Gamma_j, delta_j, B_p, max(0.05 * L_layer, 1e14),
                                 p_inj=2.4, gamma_min=50.0, gamma_max=2000.0, n_gamma=n_gamma, n_time=n_time,
                                 esc_factor=1e6, tau_vec_precomp=tau_v, compute_lag=False)
    pk_max = plasmoid_terminal_kinematics(rad_field, d_cm, Gamma_j, th_obs, th_rec,
                                          sigma=sigma, f_p=0.05, theta_j_rad=theta_j_rad,
                                          mu_eff=mu_eff, g2_fkn_eff=k_ref['mean_g2_fkn'])
    u_term_max = pk_max['u_term']

    f_classes = [0.025, 0.04, 0.06, 0.09, 0.13, 0.18]
    templates = []
    for fc in f_classes:
        u_p = float(u_term_max * np.tanh(0.05 / fc))
        Gp = float(np.sqrt(1.0 + u_p * u_p))
        bp = u_p / Gp
        Glab = float(Gamma_j * Gp * (1.0 + bj * bp * cos_th_rec))
        blab = float(np.sqrt(1.0 - 1.0 / (Glab * Glab)))
        th_lab = float(np.arctan((bp * sin_th_rec) / max(Gamma_j * (bj + bp * cos_th_rec), 1e-12)))
        d_tot = float(1.0 / (Glab * (1.0 - blab * np.cos(th_lab - th_obs))))
        boost = d_tot / delta_j
        r_p = max(fc * L_layer, 1e14)
        k = solve_flare_kinetics(rad_field, d_cm, z, Glab, d_tot, B_p, r_p,
                                 p_inj=2.4, gamma_min=50.0, gamma_max=2000.0,
                                 n_gamma=n_gamma, n_time=n_time, esc_factor=1e6,
                                 tau_vec_precomp=tau_v, compute_lag=False, return_lc=True)
        amp = (r_p**3) * (d_tot**4) * ((d_tot / Glab)**2)
        templates.append((fc, boost, k['t_obs_hr'], k['lc_le'] * amp, k['lc_he'] * amp))

    t_edges = np.arange(0.0, 150.0, 6.0)
    lags_mc = np.empty(n_realizations)
    rpk_mc = np.empty(n_realizations)
    for ir in range(n_realizations):
        le_b = np.zeros(len(t_edges) - 1)
        he_b = np.zeros(len(t_edges) - 1)
        n_mon = int(rng.integers(1, 3))
        n_med = int(rng.integers(3, 8))
        picks = list(rng.choice([4, 5], size=n_mon)) + list(rng.choice([0, 1, 2, 3], size=n_med, p=[0.35, 0.30, 0.20, 0.15]))
        for ip in picks:
            _, _, t_o, le, he = templates[ip]
            t0_hr = float(rng.uniform(12.0, 108.0))
            w_al = float(rng.uniform(0.3, 1.0))
            le_b += w_al * bin_average_lightcurve(t_o + t0_hr, le, t_edges)
            he_b += w_al * bin_average_lightcurve(t_o + t0_hr, he, t_edges)
        lags_mc[ir], rpk_mc[ir] = lccf_welsh_lag(he_b, le_b, dt_hr=6.0, max_lag_hr=48.0)

    # (1b) Same-site stochastic chains with UNORDERED random per-plasmoid spectral scatter
    #      (p_i in [1.8, 2.8], gamma_max in [800, 8000]) to test whether spectral diversity alone
    #      without time-ordered late hardening can reproduce the observed negative lags.
    rng_sc = np.random.default_rng(seed + 100)
    f_sc = [0.025, 0.05, 0.10]
    p_sc = [1.80, 2.05, 2.30, 2.55, 2.80]
    sc_templates = []
    for fc in f_sc:
        u_p = float(u_term_max * np.tanh(0.05 / fc))
        Gp = float(np.sqrt(1.0 + u_p * u_p)); bp = u_p / Gp
        Glab = float(Gamma_j * Gp * (1.0 + bj * bp * cos_th_rec))
        blab = float(np.sqrt(1.0 - 1.0 / (Glab * Glab)))
        th_lab = float(np.arctan((bp * sin_th_rec) / max(Gamma_j * (bj + bp * cos_th_rec), 1e-12)))
        d_tot = float(1.0 / (Glab * (1.0 - blab * np.cos(th_lab - th_obs))))
        r_p = max(fc * L_layer, 1e14)
        amp = (r_p**3) * (d_tot**4) * ((d_tot / Glab)**2)
        row_t = []
        for pi in p_sc:
            gmax_i = 800.0 + (2.80 - pi) * 7200.0
            k = solve_flare_kinetics(rad_field, d_cm, z, Glab, d_tot, B_p, r_p,
                                     p_inj=pi, gamma_min=50.0, gamma_max=gmax_i,
                                     n_gamma=n_gamma, n_time=n_time, esc_factor=1e6,
                                     tau_vec_precomp=tau_v, compute_lag=False, return_lc=True)
            row_t.append((k['t_obs_hr'], k['lc_le'] * amp, k['lc_he'] * amp))
        sc_templates.append(row_t)

    lags_sc = np.empty(n_realizations)
    rpk_sc = np.empty(n_realizations)
    for ir in range(n_realizations):
        le_b = np.zeros(len(t_edges) - 1); he_b = np.zeros(len(t_edges) - 1)
        n_pl = int(rng_sc.integers(4, 12))
        for _ in range(n_pl):
            isz = int(rng_sc.choice(3, p=[0.50, 0.35, 0.15]))
            ip = int(rng_sc.integers(0, len(p_sc)))
            t_o, le, he = sc_templates[isz][ip]
            t0_hr = float(rng_sc.uniform(12.0, 108.0))
            w_al = float(rng_sc.lognormal(0.0, 0.5))
            le_b += w_al * bin_average_lightcurve(t_o + t0_hr, le, t_edges)
            he_b += w_al * bin_average_lightcurve(t_o + t0_hr, he, t_edges)
        lags_sc[ir], rpk_sc[ir] = lccf_welsh_lag(he_b, le_b, dt_hr=6.0, max_lag_hr=48.0)

    # (2) Two-component spectrally distinct BLR-edge burst at d = 2.0 R_BLR
    d2_cm = 2.0 * rad_field.R_BLR
    B2_p = float(np.sqrt(2.0) * (0.40 * (PC_CM / max(d2_cm, 1e-4 * PC_CM))))
    tau2 = rad_field.tau_gg(E_obs_GeV * (1.0 + z), d2_cm, include_dt=True)
    r_env = 0.20 * (1.0 / Gamma_j) * d2_cm
    k1 = solve_flare_kinetics(rad_field, d2_cm, z, Gamma_j, delta_j, B2_p, r_env,
                              p_inj=2.8, gamma_min=50.0, gamma_max=800.0,
                              n_gamma=n_gamma, n_time=n_time, esc_factor=1e6,
                              tau_vec_precomp=tau2, compute_lag=False, return_lc=True)
    k2 = solve_flare_kinetics(rad_field, d2_cm, z, Gamma_j, delta_j, B2_p, r_env,
                              p_inj=1.8, gamma_min=50.0, gamma_max=8000.0,
                              n_gamma=n_gamma, n_time=n_time, esc_factor=1e6,
                              tau_vec_precomp=tau2, compute_lag=False, return_lc=True)
    t1, le1, he1 = k1['t_obs_hr'], k1['lc_le'], k1['lc_he']
    t2, le2, he2 = k2['t_obs_hr'], k2['lc_le'], k2['lc_he']
    tpk1 = float(t1[int(np.argmax(le1))])
    tpk2 = float(t2[int(np.argmax(he2))])
    sep_hr = abs(obs_lag_hr) * 1.4
    le1_b = bin_average_lightcurve(t1 - tpk1 + 48.0, le1 / max(float(np.trapezoid(le1, t1)), 1e-40), t_edges)
    he1_b = bin_average_lightcurve(t1 - tpk1 + 48.0, he1 / max(float(np.trapezoid(le1, t1)), 1e-40), t_edges)
    le2_b = bin_average_lightcurve(t2 - tpk2 + 48.0 + sep_hr, le2 / max(float(np.trapezoid(le2, t2)), 1e-40), t_edges)
    he2_b = bin_average_lightcurve(t2 - tpk2 + 48.0 + sep_hr, he2 / max(float(np.trapezoid(le2, t2)), 1e-40), t_edges)
    two_lag, two_rpk = lccf_welsh_lag(he1_b + 0.15 * he2_b, le1_b + 0.15 * le2_b, dt_hr=6.0, max_lag_hr=48.0)

    q10, q50, q90 = [float(x) for x in np.percentile(lags_mc, [10, 50, 90])]
    s10, s50, s90 = [float(x) for x in np.percentile(lags_sc, [10, 50, 90])]
    return dict(
        obs_lag_hr=obs_lag_hr,
        same_site_common_inj=dict(
            n_realizations=n_realizations,
            frac_neg_below_minus2hr=round(float(np.mean(lags_mc < -2.0)), 4),
            frac_within_3hr_of_obs=round(float(np.mean(np.abs(lags_mc - obs_lag_hr) <= 3.0)), 4),
            lag_p10_hr=round(q10, 2), lag_p50_hr=round(q50, 2), lag_p90_hr=round(q90, 2),
            median_r_peak=round(float(np.median(rpk_mc)), 3),
        ),
        same_site_random_spectral_scatter=dict(
            n_realizations=n_realizations, p_range=[1.80, 2.80],
            frac_neg_below_minus2hr=round(float(np.mean(lags_sc < -2.0)), 4),
            frac_within_3hr_of_obs=round(float(np.mean(np.abs(lags_sc - obs_lag_hr) <= 3.0)), 4),
            lag_p10_hr=round(s10, 2), lag_p50_hr=round(s50, 2), lag_p90_hr=round(s90, 2),
            median_r_peak=round(float(np.median(rpk_sc)), 3),
        ),
        two_component_spectral_contrast=dict(
            d_over_RBLR=2.0, peak_delay_hr=round(sep_hr, 1),
            lccf_lag_hr=round(two_lag, 2), r_peak=round(two_rpk, 3),
        ),
    )

# ---------------------------------------------------------------------------
# 5. Built-In Verification, Limiting-Case & Convergence Benchmark Suite
# ---------------------------------------------------------------------------
def run_verification_suite():
    t0 = time.time()
    res = {}
    print("========================================================================")
    print("PC-005791 PHYSICS KERNEL — LIMITING CASES & CONVERGENCE SUITE")
    print("========================================================================")

    # --- Limiting Case 1: Gould & Schreder (1967) threshold & peak cross-section ---
    s_grid = np.geomspace(1.0001, 50.0, 20000)
    sig_ratio = sigma_gg(s_grid) / SIGMA_T
    imax = int(np.argmax(sig_ratio))
    s_pk, sig_pk = float(s_grid[imax]), float(sig_ratio[imax])
    E_th_Lya_z0 = (ME_C2_EV**2) / (10.20 * GEV_TO_EV)
    res['gould_schreder'] = dict(s_peak=s_pk, sigma_peak_over_sigmaT=sig_pk, E_th_Lya_z0_GeV=E_th_Lya_z0)
    print(f"[Limiting Case 1] Gould & Schreder (1967): s_pk={s_pk:.4f} (exact 1.9679), sigma_pk/sigma_T={sig_pk:.5f} (exact 0.25564), E_th(LyA,z=0)={E_th_Lya_z0:.4f} GeV")
    assert abs(sig_pk - 0.25564) < 1e-4 and abs(E_th_Lya_z0 - 25.60) < 0.01
    # Also verify exact Jones/Moderski f_KN(b) continuity at b=0.1 and exact bolometric IC conservation
    fkn_cont = abs(float(f_kn_exact(0.0999999)) - float(f_kn_exact(0.1000001)))
    g_chk = np.array([100.0, 500.0, 2000.0, 10000.0])
    eps_chk = 204.0  # ~10.2 eV * Gamma_j=20
    E_chk = np.geomspace(1e2, 1e11, 2000)
    dlnE_chk = np.gradient(np.log(E_chk))
    K_chk = jones_ic_kernel(g_chk, eps_chk, E_chk)
    bol_errs = {}
    for ig, gv in enumerate(g_chk):
        bv = 4.0 * gv * eps_chk / ME_C2_EV
        P_ex = (4.0 / 3.0) * SIGMA_T * C_CGS * (gv**2) * float(f_kn_exact(bv))
        P_num = float(np.sum(K_chk[:, ig] * dlnE_chk))
        bol_errs[f"g{int(gv)}"] = abs(P_num - P_ex) / P_ex
    max_bol_err = float(max(bol_errs.values()))
    res['jones_bolometric_conservation'] = dict(rel_errs=bol_errs, max_rel_err=max_bol_err)
    print(f"                  Jones-KN f_KN continuity at b=0.1: {fkn_cont:.2e}, bolometric IC integral max rel err={max_bol_err:.2e}")
    assert fkn_cont < 1e-6 and max_bol_err < 1e-3

    # Verify exact bin-boundary integration in bin_average_lightcurve (flux conservation & coarse grid dt_fine > dt_bin)
    t_coarse = np.arange(0.0, 77.0, 7.0)  # dt_fine = 7 hr > dt_bin = 6 hr!
    y_coarse = np.exp(-0.5 * ((t_coarse - 35.0) / 12.0)**2)
    edges_6 = np.arange(-6.0, 90.0, 6.0)
    b_coarse = bin_average_lightcurve(t_coarse, y_coarse, edges_6)
    flux_cons_err = abs(float(np.sum(b_coarse * 6.0)) - float(np.trapezoid(y_coarse, t_coarse))) / float(np.trapezoid(y_coarse, t_coarse))
    y_const = np.ones_like(t_coarse)
    b_const = bin_average_lightcurve(t_coarse, y_const, np.arange(6.0, 66.0, 6.0))
    const_err = float(np.max(np.abs(b_const - 1.0)))
    res['bin_average_boundary_check'] = dict(flux_cons_rel_err=flux_cons_err, coarse_const_err=const_err)
    print(f"                  bin_average_lightcurve boundary check (dt_f=7h > dt_b=6h): flux_err={flux_cons_err:.2e}, const_err={const_err:.2e}")
    assert flux_cons_err < 1e-12 and const_err < 1e-12

    # --- Limiting Case 2: Exact radiation density u(0), u(l>>R), and comoving (4/3) Gamma^2 boost ---
    rf_thin = ExternalRadiationField(Ldisk_46=1.0, xi_BLR=0.10, xi_DT=0.0, geometry='shell', shell_half_width=0.0, n_mu=128, n_l=256)
    cf0 = rf_thin.comoving_fields(1e-4 * rf_thin.R_BLR, Gamma_j=20.0)
    # Sum L_i / (4 pi R_i^2 c) analytically across the 8 stratified lines
    u_an_0 = sum((0.10 * f * 1e46) / (4.0 * np.pi * (r_rat * rf_thin.R_BLR)**2 * C_CGS) for _, _, r_rat, f in BLR_LINES)
    u_an_far = (0.10 * 1e46) / (4.0 * np.pi * (50.0 * rf_thin.R_BLR)**2 * C_CGS)
    cf_far = rf_thin.comoving_fields(50.0 * rf_thin.R_BLR, Gamma_j=20.0)
    boost_exact = (1.0 + (1.0 / 3.0) * (1.0 - 1.0 / 400.0)) * 400.0
    rel_u0 = abs(cf0['u_BLR_lab'] - u_an_0) / u_an_0
    rel_ufar = abs(cf_far['u_BLR_lab'] - u_an_far) / u_an_far
    rel_boost = abs((cf0['u_BLR_com'] / cf0['u_BLR_lab']) - boost_exact) / boost_exact
    res['radiation_limits'] = dict(rel_err_u0=rel_u0, rel_err_ufar=rel_ufar, rel_err_comoving_boost=rel_boost)
    print(f"[Limiting Case 2] Shell radiation limits: err(u0)={rel_u0:.2e}, err(u_far)={rel_ufar:.2e}, err(4/3 Gamma^2 boost)={rel_boost:.2e}")
    assert rel_u0 < 1e-4 and rel_ufar < 1e-3 and rel_boost < 1e-4

    # --- Limiting Case 3: Dmytriiev+2025 (4FGL J0733.8+0455, z=3.01, logLd=46.60) & Meyer+2019 benchmarks ---
    # 4FGL J0733.8+0455: z=3.01, L_D=10^46.60=3.98e46 erg/s -> R_BLR=0.1995 pc; check tau(E_obs=10 GeV -> E_rest=40.1 GeV) across d/R_BLR
    rf_d25 = ExternalRadiationField(Ldisk_46=10**0.60, xi_BLR=0.10, xi_DT=0.30, geometry='shell', n_mu=128, n_l=256)
    d25_scan = {}
    for frac in [0.5, 0.8, 0.95, 1.0, 1.2, 1.5, 2.0]:
        t10 = rf_d25.tau_gg(10.0 * (1.0 + 3.01), frac * rf_d25.R_BLR)
        e1 = rf_d25.energy_tau_unity(frac * rf_d25.R_BLR, z=3.01)
        d25_scan[f"{frac:.2f}"] = dict(tau_10GeV_obs=round(t10, 3), E_tau1_obs_GeV=round(e1, 2))
    res['dmytriiev25_benchmark'] = d25_scan
    print(f"[Limiting Case 3a] Dmytriiev+25 J0733.8+0455 (z=3.01, L_D=10^46.6): at d/R_BLR=0.95, tau(10 GeV obs)={d25_scan['0.95']['tau_10GeV_obs']:.2f}, E_(tau=1)={d25_scan['0.95']['E_tau1_obs_GeV']:.2f} GeV (vs 0.5 R_BLR tau={d25_scan['0.50']['tau_10GeV_obs']:.2f}, 1.5 R_BLR tau={d25_scan['1.50']['tau_10GeV_obs']:.2f})")

    # Meyer+2019 Table 5 benchmark (ring geometry as used by Meyer+19 / Finke 2016 vs shell geometry)
    # 3C 279 (z=0.5362, L_D=1.11e46, r_lim=0.64 R_Lya -> Meyer E_tau1=42.91 GeV; r_lim=1.91 R_Lya -> 107.91 GeV)
    # 3C 454.3 (z=0.859, L_D=7.19e46, r_lim=1.36 R_Lya -> Meyer E_tau1=28.73 GeV)
    m19_bench = {}
    for tag, z_b, ld_b, r_frac, e_m19 in [
        ('3C279_f1', 0.5362, 1.11, 0.64, 42.91),
        ('3C279_f2', 0.5362, 1.11, 1.91, 107.91),
        ('3C454_f1', 0.8590, 7.19, 1.36, 28.73),
    ]:
        rf_ring = ExternalRadiationField(Ldisk_46=ld_b, xi_BLR=0.10, xi_DT=0.0, geometry='ring', n_mu=64, n_l=256)
        rf_sh = ExternalRadiationField(Ldisk_46=ld_b, xi_BLR=0.10, xi_DT=0.0, geometry='shell', n_mu=128, n_l=256)
        e_ring = rf_ring.energy_tau_unity(r_frac * rf_ring.R_BLR, z=z_b)
        e_sh = rf_sh.energy_tau_unity(r_frac * rf_sh.R_BLR, z=z_b)
        m19_bench[tag] = dict(Meyer19_Etau1=e_m19, our_ring_Etau1=round(e_ring, 2), our_shell_Etau1=round(e_sh, 2))
    res['meyer19_benchmark'] = m19_bench
    print(f"[Limiting Case 3b] Meyer+19 Table 5 E_(tau=1) [GeV]: {m19_bench}")

    # --- Limiting Case 4: Zero-drag Christie+2019, Beloborodov (2017) exact drag limits & kinetic conservation ---
    rf_zero = ExternalRadiationField(Ldisk_46=1.0, xi_BLR=0.0, xi_DT=0.0, geometry='shell', n_mu=64, n_l=128)
    pk_free = plasmoid_terminal_kinematics(rf_zero, 1.0 * PC_CM, Gamma_j=15.0, theta_obs_rad=1.0/15.0, theta_rec_rad=0.0, sigma=10.0)
    err_c19 = abs(pk_free['Gamma_p'] - np.sqrt(11.0)) / np.sqrt(11.0)
    # Exact Beloborodov (2017) stress-energy tensor limits:
    # (a) Isotropic field (mu_bar=0, mu2_bar=1/3): F_proj = (4/3) Gamma_p^2 beta_p
    u_test = 3.0; G_test = np.sqrt(10.0); b_test = u_test / G_test
    err_iso = abs(exact_drag_flux_projection(u_test, 0.37, 0.0, 1.0/3.0) - (4.0/3.0)*(G_test**2)*b_test) / ((4.0/3.0)*(G_test**2)*b_test)
    # (b) Pure head-on beam (mu_bar=-1, mu2_bar=1): theta_rec=0 -> G^2(1+b)^2, theta_rec=90 -> G^2 b
    err_ho0 = abs(exact_drag_flux_projection(u_test, 1.0, -1.0, 1.0) - (G_test**2)*((1.0+b_test)**2)) / ((G_test**2)*((1.0+b_test)**2))
    err_ho90 = abs(exact_drag_flux_projection(u_test, 0.0, -1.0, 1.0) - (G_test**2)*b_test) / ((G_test**2)*b_test)
    # (c) Exact sigma cancellation in D_drag (Beloborodov Eq. 36): D(sig=30)/D(sig=10) ~ (31/30)/(11/10) ~ 0.96
    rf_std = ExternalRadiationField(Ldisk_46=2.0, xi_BLR=0.10, xi_DT=0.30, geometry='shell', n_mu=128, n_l=256)
    pk_s10 = plasmoid_terminal_kinematics(rf_std, 0.8*rf_std.R_BLR, 20.0, 1.0/20.0, 0.5*np.pi, sigma=10.0, mu_eff=60.0, g2_fkn_eff=450.0)
    pk_s30 = plasmoid_terminal_kinematics(rf_std, 0.8*rf_std.R_BLR, 20.0, 1.0/20.0, 0.5*np.pi, sigma=30.0, mu_eff=60.0, g2_fkn_eff=450.0)
    sig_ratio = pk_s30['D_drag'] / pk_s10['D_drag']
    assert err_iso < 1e-14 and err_ho0 < 1e-14 and err_ho90 < 1e-14 and abs(sig_ratio - 0.968) < 0.02

    kin_blr = solve_flare_kinetics(rf_std, 0.5 * rf_std.R_BLR, z=0.859, Gamma_tot=15.0, delta_tot=24.0, B_G=1.5, r_com_cm=3e15, n_gamma=400, n_time=400)
    kin_dt = solve_flare_kinetics(rf_std, 0.5 * rf_std.R_DT, z=0.859, Gamma_tot=15.0, delta_tot=24.0, B_G=0.15, r_com_cm=3e15, n_gamma=400, n_time=400)
    res['christie19_and_kinetic_limits'] = dict(
        free_plasmoid_Gamma_p=pk_free['Gamma_p'], exact_sqrt_1psigma=float(np.sqrt(11.0)), rel_err_c19=err_c19,
        beloborodov_iso_err=err_iso, beloborodov_headon0_err=err_ho0, beloborodov_headon90_err=err_ho90,
        D_sig30_over_sig10=sig_ratio,
        kinetic_cons_err_BLR=kin_blr['cons_err'], kinetic_cons_err_DT=kin_dt['cons_err'],
        BLR_lag_hr=kin_blr['lccf_lag_hr'], DT_lag_hr=kin_dt['lccf_lag_hr'],
        BLR_tcool316_hr=kin_blr['t_cool_316_obs_hr'], DT_tcool316_hr=kin_dt['t_cool_316_obs_hr'],
        BLR_betaLP=kin_blr['beta_LP'], DT_betaLP=kin_dt['beta_LP'],
    )
    print(f"[Limiting Case 4] Free plasmoid Gamma_p={pk_free['Gamma_p']:.6f} vs sqrt(11)={np.sqrt(11.0):.6f} (err={err_c19:.2e}); Beloborodov tensor errs=({err_iso:.1e}, {err_ho0:.1e}, {err_ho90:.1e}), D(sig=30)/D(sig=10)={sig_ratio:.4f}; kinetic cons err={kin_blr['cons_err']:.2e}/{kin_dt['cons_err']:.2e}")
    print(f"                  Kinetic BLR (0.5 R_BLR): t_cool(316MeV)={kin_blr['t_cool_316_obs_hr']*60:.2f} min, lag={kin_blr['lccf_lag_hr']:+.2f} hr, beta_LP={kin_blr['beta_LP']:.3f}")
    print(f"                  Kinetic DT  (0.5 R_DT) : t_cool(316MeV)={kin_dt['t_cool_316_obs_hr']:.2f} hr, lag={kin_dt['lccf_lag_hr']:+.2f} hr, beta_LP={kin_dt['beta_LP']:.3f}")
    assert err_c19 < 1e-10 and kin_blr['cons_err'] < 1e-10 and kin_dt['cons_err'] < 1e-10

    # --- Convergence Table 1: tau_{gg} Quadrature (4 levels, one beyond relied-on 128x256) ---
    conv_tau = []
    print("\n[Convergence 1] tau_gg Quadrature (3C 454.3 L_D=7.19e46, d=0.95 R_BLR, E_rest=50 & 100 GeV):")
    for nm, nl in [(32, 64), (64, 128), (128, 256), (256, 512)]:
        rf_c = ExternalRadiationField(Ldisk_46=7.19, xi_BLR=0.10, xi_DT=0.30, geometry='shell', n_mu=nm, n_l=nl)
        t50 = rf_c.tau_gg(50.0, 0.95 * rf_c.R_BLR)
        t100 = rf_c.tau_gg(100.0, 0.95 * rf_c.R_BLR)
        e1 = rf_c.energy_tau_unity(0.95 * rf_c.R_BLR, z=0.859)
        conv_tau.append(dict(n_mu=nm, n_l=nl, tau_50GeV=t50, tau_100GeV=t100, E_tau1_GeV=e1))
        print(f"  ({nm:3d} x {nl:3d}): tau(50GeV)={t50:.6f}, tau(100GeV)={t100:.6f}, E_(tau=1)={e1:.4f} GeV")
    res['conv_tau'] = conv_tau

    # --- Convergence Table 2: Kinetic PDE Solver (4 levels, one beyond relied-on 400x400) ---
    # Tested across default (esc=20), closed magnetic island (esc=1e6), and open shock advection (esc=3)
    conv_kin = []
    conv_kin_closed = []
    conv_kin_shock = []
    print("\n[Convergence 2] Kinetic PDE Solver (d=0.5 R_DT, L_D=2e46, B=0.15 G):")
    for ng, nt in [(100, 100), (200, 200), (400, 400), (800, 800)]:
        kc = solve_flare_kinetics(rf_std, 0.5 * rf_std.R_DT, z=0.859, Gamma_tot=15.0, delta_tot=24.0, B_G=0.15, r_com_cm=3e15, n_gamma=ng, n_time=nt, esc_factor=20.0, compute_lccf_6hr=True)
        conv_kin.append(dict(n_gamma=ng, n_time=nt, lag_hr=kc['lccf_lag_hr'], lccf_6hr_hr=kc['lccf_6hr_hr'], cent_lag_hr=kc['cent_lag_hr'],
                             tau_decay_hr=kc['tau_decay_316_hr'], beta_LP=kc['beta_LP'], R_gam_opt=kc['R_gam_opt_ene'],
                             mean_g2_fkn=kc['mean_g2_fkn'], cons_err=kc['cons_err']))
        kcl = solve_flare_kinetics(rf_std, 0.5 * rf_std.R_DT, z=0.859, Gamma_tot=15.0, delta_tot=24.0, B_G=0.15, r_com_cm=3e15, n_gamma=ng, n_time=nt, esc_factor=1e6, compute_lag=False, compute_lccf_6hr=True)
        conv_kin_closed.append(dict(n_gamma=ng, n_time=nt, lccf_6hr_hr=kcl['lccf_6hr_hr'], cent_lag_hr=kcl['cent_lag_hr'], tau_decay_hr=kcl['tau_decay_316_hr'],
                                    beta_LP=kcl['beta_LP'], R_gam_opt=kcl['R_gam_opt_ene'], mean_g2_fkn=kcl['mean_g2_fkn'], cons_err=kcl['cons_err']))
        ksh = solve_flare_kinetics(rf_std, 0.5 * rf_std.R_DT, z=0.859, Gamma_tot=15.0, delta_tot=24.0, B_G=0.15, r_com_cm=3e15, n_gamma=ng, n_time=nt, esc_factor=3.0, compute_lag=False, compute_lccf_6hr=True)
        conv_kin_shock.append(dict(n_gamma=ng, n_time=nt, lccf_6hr_hr=ksh['lccf_6hr_hr'], cent_lag_hr=ksh['cent_lag_hr'], tau_decay_hr=ksh['tau_decay_316_hr'],
                                   beta_LP=ksh['beta_LP'], R_gam_opt=ksh['R_gam_opt_ene'], mean_g2_fkn=ksh['mean_g2_fkn'], cons_err=ksh['cons_err']))
        print(f"  ({ng:3d} x {nt:3d}): esc20(lccf6={kc['lccf_6hr_hr']:+.4f}, clag={kc['cent_lag_hr']:+.4f}, tdec={kc['tau_decay_316_hr']:.4f}, bLP={kc['beta_LP']:.5f}) | closed(lccf6={kcl['lccf_6hr_hr']:+.4f}, clag={kcl['cent_lag_hr']:+.4f}, tdec={kcl['tau_decay_316_hr']:.4f}) | shock(lccf6={ksh['lccf_6hr_hr']:+.4f}, clag={ksh['cent_lag_hr']:+.4f}, tdec={ksh['tau_decay_316_hr']:.4f})")
    res['conv_kin'] = conv_kin
    res['conv_kin_closed'] = conv_kin_closed
    res['conv_kin_shock'] = conv_kin_shock

    res['runtime_sec'] = time.time() - t0
    out_kb = os.path.join(ROOT, 'kernel_benchmarks.json')
    with open(out_kb, 'w', encoding='utf-8') as fh:
        json.dump(res, fh, indent=2, allow_nan=False)
    print(f"\nKernel verification suite passed in {res['runtime_sec']:.2f} s. Saved {out_kb}.")
    return res

if __name__ == '__main__':
    run_verification_suite()
