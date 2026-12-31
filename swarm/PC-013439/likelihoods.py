"""Fast, exact public cosmological likelihoods for PC-008161.

Data sources:
  - DESI DR2 BAO (13 points, full covariance): CobayaSampler/bao_data/desi_bao_dr2
  - Pantheon+ SNe Ia (1580 calibrated w/ SH0ES M_B = -19.253 +/- 0.027 matching Zhou+2026 arXiv:2606.12822;
    also unanchored 1580 and full Pantheon+SH0ES 1657 w/ 77 Cepheid calibrators):
    PantheonPlusSH0ES/DataRelease
  - Compressed Planck CMB priors:
      * 'Plc4D_P18'        : Calibrated Planck 2018 TT,TE,EE+lowE+lensing correlated [100*theta_*, omega_b, omega_c]
                             using the exact published Planck 2018 PR3 (PLA R3.00 base_plikHM_TTTEEE_lowl_lowE_lensing)
                             3x3 covariance matrix (std = [0.0003068, 0.0001458, 0.0011782];
                             corr: rho(theta_*,wb)=+0.3481, rho(theta_*,wc)=-0.3287, rho(wb,wc)=-0.5260)
      * 'Plc4D_P18_diag'   : Diagonal Planck 2018 Table 2 [100*theta_*, omega_b, omega_c] (audit baseline)
      * 'Plc4D_P18_nolens' : Exact Planck 2018 PR3 TT,TE,EE+lowl+lowE (no lensing) correlated [100*theta_*, wb, wc]
      * 'DESI_PR4'         : DESI DR2 Appendix A / Lemos & Lewis (2023) CamSpec PR4 late-time-independent compressed CMB
      * 'Plc4D'            : [100*theta_*, omega_b, omega_c] (n_s marginalized via Schur complement)
      * 'Plc4D_EDE'        : Plc4D with EDE early-ISW compensation delta(omega_c)/omega_c = c_EDE * (1/alpha - 1)
      * 'PlcShift3D'       : [R, l_A, omega_b] (Chen+2019 Planck 2018 TT,TE,EE+lowE)
  - SDSS DR12/DR16 RSD f*sigma_8(z) check (optional diagnostic)
  - SH0ES H_0 = 73.17 +/- 0.86 km/s/Mpc (primary, matching 2606.12822) and 73.04 +/- 1.04 (Brout+2022)
"""

import os
import numpy as np
import pandas as pd
import scipy.linalg as la
from scipy.stats import chi2 as chi2_dist, norm

from dark_sector_models import (
    C_KM_S, OMEGA_G, OMEGA_R_REL, OMEGA_R_ALL, MNU_DEFAULT,
    omega_nu_of_z, z_star_hu_sugiyama, rs_integral, rs_star_planck_calibrated,
    RS_PLANCK18_CAL, rd_planck_calibrated,
    eval_ide_background,
)

def _resolve_data_dir(*rel_candidates):
    """Locate public cosmological data directories cleanly from submission/ or nested directories."""
    here = os.path.dirname(os.path.abspath(__file__))
    env_root = os.environ.get('COSMO_DATA_DIR')
    roots = ([env_root] if env_root else []) + [
        here,
        os.path.abspath(os.path.join(here, '..')),
        os.path.abspath(os.path.join(here, '..', '..')),
        os.path.abspath(os.path.join(here, '..', '..', '..')),
    ]
    for root in roots:
        for rel in rel_candidates:
            cand = os.path.join(root, rel)
            if os.path.isdir(cand):
                return cand
    return os.path.join(roots[1], rel_candidates[0])


REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
DESI_DIR = _resolve_data_dir(os.path.join('.tmp', 'data', 'desi_dr2'), os.path.join('data', 'desi_dr2'), 'desi_dr2')
PP_DIR = _resolve_data_dir(os.path.join('.tmp', 'data', 'pantheon_plus'), os.path.join('data', 'pantheon_plus'), 'pantheon_plus')
BAO_DATA_DIR = _resolve_data_dir(os.path.join('.tmp', 'src', 'bao_data'), os.path.join('data', 'bao_data'), 'bao_data')

# Gauss-Legendre quadrature nodes on [0, 1] for ultra-fast, high-accuracy distance integrals
_GL_N_LOW = 64
_GL_X_LOW, _GL_W_LOW = np.polynomial.legendre.leggauss(_GL_N_LOW)
_GL_T_LOW = 0.5 * (_GL_X_LOW + 1.0)
_GL_WT_LOW = 0.5 * _GL_W_LOW

_GL_N_HIGH = 96
_GL_X_HIGH, _GL_W_HIGH = np.polynomial.legendre.leggauss(_GL_N_HIGH)
_GL_T_HIGH = 0.5 * (_GL_X_HIGH + 1.0)
_GL_WT_HIGH = 0.5 * _GL_W_HIGH


def tension_sigma(T_val, dof):
    """Exact chi2(dof) -> p-value -> two-sided Gaussian-equivalent sigma."""
    if T_val <= 0.0:
        return 0.0
    p = chi2_dist.sf(T_val, df=dof)
    if p <= 0.0:
        return float(np.sqrt(T_val))
    return float(norm.isf(0.5 * p))


class FastCosmoLikelihoods:
    def __init__(self, desi_dir=DESI_DIR, pp_dir=PP_DIR,
                 sn_mode='pp1580_MB', MB_mean=-19.253, MB_sig=0.027,
                 z_gl_low=64, z_gl_high=96):
        self.sn_mode = sn_mode
        self.MB_mean = MB_mean
        self.MB_sig = MB_sig

        # Quadrature resolution (configurable for convergence check!)
        xl, wl = np.polynomial.legendre.leggauss(z_gl_low)
        self.gl_t_low = 0.5 * (xl + 1.0)
        self.gl_w_low = 0.5 * wl
        xh, wh = np.polynomial.legendre.leggauss(z_gl_high)
        self.gl_t_high = 0.5 * (xh + 1.0)
        self.gl_w_high = 0.5 * wh

        # --- Load DESI DR2 BAO ---
        rows = []
        with open(os.path.join(desi_dir, 'desi_gaussian_bao_ALL_GCcomb_mean.txt')) as f:
            for line in f:
                if line.strip() and not line.startswith('#'):
                    z, v, q = line.split()
                    rows.append((float(z), float(v), q))
        self.bao_z = np.array([r[0] for r in rows])
        self.bao_obs = np.array([r[1] for r in rows])
        self.bao_type = [r[2] for r in rows]
        self.bao_cov = np.loadtxt(os.path.join(desi_dir, 'desi_gaussian_bao_ALL_GCcomb_cov.txt'))
        self.bao_inv = la.inv(self.bao_cov)
        self.bao_z_unique = np.unique(self.bao_z)
        self.bao_z_max = float(self.bao_z.max())

        # --- Load Pantheon+ ---
        sn_df = pd.read_csv(os.path.join(pp_dir, 'Pantheon+SH0ES.dat'), sep=r'\s+')
        with open(os.path.join(pp_dir, 'Pantheon+SH0ES_STAT+SYS.cov')) as f:
            n_full = int(f.readline())
            cov_full = np.loadtxt(f).reshape((n_full, n_full))

        if sn_mode in ('pp1580_MB', 'pp1580_unanch'):
            mask = (sn_df['zHD'].values > 0.01) & (sn_df['IS_CALIBRATOR'].values == 0)
        elif sn_mode == 'pp1590_MB':
            mask = sn_df['zHD'].values > 0.01
        elif sn_mode == 'pp1657_SH0ES':
            mask = (sn_df['zHD'].values > 0.01) | (sn_df['IS_CALIBRATOR'].values == 1)
        else:
            raise ValueError(f"Unknown sn_mode: {sn_mode}")

        self.sn_n = int(mask.sum())
        self.sn_zHD = sn_df['zHD'].values[mask].astype(float)
        self.sn_zHEL = sn_df['zHEL'].values[mask].astype(float)
        self.sn_mb = sn_df['m_b_corr'].values[mask].astype(float)
        self.sn_iscal = sn_df['IS_CALIBRATOR'].values[mask].astype(bool)
        self.sn_ceph = sn_df['CEPH_DIST'].values[mask].astype(float)
        self.sn_z_max = float(self.sn_zHD[~self.sn_iscal].max()) if np.any(self.sn_iscal) else float(self.sn_zHD.max())

        C_sn = cov_full[np.ix_(mask, mask)]
        L_sn = la.cholesky(C_sn, lower=True)
        self.sn_Cinv = la.cho_solve((L_sn, True), np.eye(self.sn_n))
        ones = np.ones(self.sn_n)
        self.sn_C1 = self.sn_Cinv @ ones
        self.sn_C11 = float(ones @ self.sn_C1)
        # Precompute marginalized precision matrix for unanchored mode
        if sn_mode == 'pp1580_unanch' or sn_mode == 'pp1657_SH0ES':
            self.sn_M = self.sn_Cinv - np.outer(self.sn_C1, self.sn_C1) / self.sn_C11
        else:
            self.sn_M = self.sn_Cinv - np.outer(self.sn_C1, self.sn_C1) / (self.sn_C11 + 1.0 / self.MB_sig ** 2)

        self._sn_nc_mask = ~self.sn_iscal
        self._sn_z_min = float(self.sn_zHD[self._sn_nc_mask].min())
        self._sn_z_max_nc = float(self.sn_zHD[self._sn_nc_mask].max())

        # Precompute composite redshift grid dense at low z for exact Pantheon+ d_L(z)
        self.z_low_max = max(self.bao_z_max, self.sn_z_max) * 1.01
        self.z_grid_low = np.unique(np.concatenate([
            np.linspace(0.0, 0.1, 60),
            np.linspace(0.1, 0.5, 60),
            np.linspace(0.5, self.z_low_max, 100),
        ]))

        # --- Compressed Planck priors from Zhou+2026 repo (likelihoods.py) ---
        plc4_obs = np.array([1.04187256, 0.02236025, 0.11974027, 0.96614270])
        plc4_inv = np.array([
            [12028920.31264298, -1213485.43515434,   295825.72930406,  -118183.87179016],
            [-1213485.43515435, 59536478.84290127,  3822952.82218991,  -324666.30456865],
            [  295825.72930406,  3822952.82218990,  1287228.28461680,   233412.53031703],
            [ -118183.87179016,  -324666.30456865,   233412.53031703,   112093.36618637],
        ])
        A = plc4_inv[:3, :3]; b = plc4_inv[:3, 3:4]; d = plc4_inv[3, 3]
        self.plc4_obs = plc4_obs[:3]
        self.plc4_inv = A - (b @ b.T) / d

        # Shift prior (R, l_A, wb) from Zhou+2026 repo (Chen+2019 Planck18 TT,TE,EE+lowE)
        self.shift_obs = np.array([1.750235, 301.4707, 0.02235976])
        self.shift_inv = np.array([
            [  94392.3971,  -1360.4913,  1664517.2916],
            [  -1360.4913,    161.4349,     3671.6180],
            [1664517.2916,   3671.6180, 79719182.5162],
        ])

        # Standard Planck 2018 TT,TE,EE+lowl+lowE+lensing compressed [100*theta_*, wb, wc]:
        # Target mean from Planck 2018 VI Table 2 (arXiv:1807.06209); exact 3x3 covariance from
        # official Planck Legacy Archive R3.00 chains (base_plikHM_TTTEEE_lowl_lowE_lensing):
        #   stds = [0.00030679, 0.00014575, 0.00117822]
        #   corr = [[1.0, +0.348108, -0.328685], [+0.348108, 1.0, -0.525992], [-0.328685, -0.525992, 1.0]]
        self.p18_obs = np.array([1.04110, 0.02237, 0.1200])
        self.p18_chain_obs = np.array([1.04109894, 0.02237320, 0.11999377])
        self.p18_cov = np.array([
            [ 9.41205463e-08,  1.55656038e-08, -1.18808422e-07],
            [ 1.55656038e-08,  2.12431429e-08, -9.03260957e-08],
            [-1.18808422e-07, -9.03260957e-08,  1.38819407e-06],
        ])
        self.p18_inv = la.inv(self.p18_cov)

        # Audit / sensitivity compressed CMB covariances:
        # (a) Diagonal Planck 2018 Table 2 approximation (previous submission)
        self.p18_diag_inv = np.diag([1.0 / 0.00031 ** 2, 1.0 / 0.00015 ** 2, 1.0 / 0.0012 ** 2])
        # (b) Plc4D correlation structure rescaled to Planck 2018 Table 2 stds (reviewer cross-check)
        _cov_plc4 = la.inv(self.plc4_inv)
        _sd_plc4 = np.sqrt(np.diag(_cov_plc4))
        _corr_plc4 = _cov_plc4 / np.outer(_sd_plc4, _sd_plc4)
        _sd_tab2 = np.array([0.00031, 0.00015, 0.0012])
        self.p18_plc4corr_cov = _corr_plc4 * np.outer(_sd_tab2, _sd_tab2)
        self.p18_plc4corr_inv = la.inv(self.p18_plc4corr_cov)
        # (c) Official Planck 2018 PR3 TT,TE,EE+lowl+lowE (no lensing; PLA R3.00 base_plikHM_TTTEEE_lowl_lowE)
        self.p18_nolens_obs = np.array([1.04108750, 0.02235975, 0.12020024])
        self.p18_nolens_cov = np.array([
            [ 9.29928381e-08,  1.46575951e-08, -1.38258179e-07],
            [ 1.46575951e-08,  2.21416490e-08, -1.17870345e-07],
            [-1.38258179e-07, -1.17870345e-07,  1.86644496e-06],
        ])
        self.p18_nolens_inv = la.inv(self.p18_nolens_cov)
        # (d) DESI DR2 Appendix A (arXiv:2503.14738) / Lemos & Lewis (2023, arXiv:2302.12911)
        #     CamSpec PR4 late-time-independent prior transformed from (theta_*, wb, wbc) -> (100*theta_*, wb, wc)
        _mu_desi = np.array([0.01041, 0.02223, 0.14208])
        _cov_desi = 1e-9 * np.array([
            [ 0.006621,  0.12444, -1.1929],
            [ 0.12444,  21.344,  -94.001],
            [-1.1929,  -94.001, 1488.4],
        ])
        _J_desi = np.array([[100.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, -1.0, 1.0]])
        self.desi_pr4_obs = _J_desi @ _mu_desi
        self.desi_pr4_cov = _J_desi @ _cov_desi @ _J_desi.T
        self.desi_pr4_inv = la.inv(self.desi_pr4_cov)

        # --- Load SDSS DR12/DR16 f*sigma8 measurements (optional growth consistency check) ---
        self.fs8_data = None
        dr16_lrg = os.path.join(BAO_DATA_DIR, 'sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8.dat')
        dr16_qso = os.path.join(BAO_DATA_DIR, 'sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8.dat')
        if os.path.exists(dr16_lrg) and os.path.exists(dr16_qso):
            # Extract uncorrelated f*sigma8 summary points at z = 0.38, 0.51, 0.698, 1.48
            # with exact diagonal variances from the published covariance matrices!
            lrg_cov = np.loadtxt(os.path.join(BAO_DATA_DIR, 'sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8_covtot.txt'))
            qso_cov = np.loadtxt(os.path.join(BAO_DATA_DIR, 'sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8_covtot.txt'))
            fs8_idx = [2, 5, 8]
            self.fs8_z = np.array([0.38, 0.51, 0.698, 1.48])
            self.fs8_obs = np.array([0.4974, 0.4590, 0.4730, 0.462])
            c_sub = np.zeros((4, 4))
            c_sub[:3, :3] = lrg_cov[np.ix_(fs8_idx, fs8_idx)]
            c_sub[3, 3] = qso_cov[2, 2]
            self.fs8_inv = la.inv(c_sub)
            self.fs8_cov = c_sub
            self.fs8_data = True

    def _compute_chi_low_and_E(self, wb, wc, h, kernel, xi, w, wa, a_on, xi1, z_t):
        """Compute E(z) and dimensionless comoving distance chi(z) = int_0^z dz'/E(z') on z_grid_low."""
        zg = self.z_grid_low
        ag = 1.0 / (1.0 + zg)
        _, _, _, _, E2 = eval_ide_background(
            ag, wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
            a_on=a_on, xi1=xi1, z_t=z_t, n_rk=600
        )
        if np.any(E2 <= 0.0) or not np.all(np.isfinite(E2)):
            return None, None
        invE = 1.0 / np.sqrt(E2)
        chi = np.concatenate([[0.0], np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(zg))])
        return np.sqrt(E2), chi

    def _compute_chi_star(self, z_star, wb, wc, h, kernel, xi, w, wa, a_on, xi1, z_t):
        """Compute dimensionless comoving distance I_* = int_0^{z_*} dz/E(z) via split Gauss-Legendre."""
        # Split at z_split = min(3.0, z_star) and log-space in a = 1/(1+z) above z_split for accuracy!
        z_sp = min(3.0, z_star)
        # Segment 1: z in [0, z_sp]
        z1 = z_sp * self.gl_t_low
        a1 = 1.0 / (1.0 + z1)
        # Segment 2: a in [1/(1+z_star), 1/(1+z_sp)] using ln(a)
        a_min = 1.0 / (1.0 + z_star)
        a_sp = 1.0 / (1.0 + z_sp)
        x_lo, x_hi = np.log(a_min), np.log(a_sp)
        x2 = x_lo + (x_hi - x_lo) * self.gl_t_high
        a2 = np.exp(x2)

        a_all = np.concatenate([a1, a2])
        _, Oc_all, Ode_all, _, E2_all = eval_ide_background(
            a_all, wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
            a_on=a_on, xi1=xi1, z_t=z_t, n_rk=800
        )
        if np.any(E2_all <= 0.0) or not np.all(np.isfinite(E2_all)):
            return None, None, None
        n1 = len(a1)
        I1 = z_sp * float(np.sum(self.gl_w_low / np.sqrt(E2_all[:n1])))
        # dz / E(z) = -da / (a^2 E) = -d(ln a) / (a E)
        I2 = (x_hi - x_lo) * float(np.sum(self.gl_w_high / (a2 * np.sqrt(E2_all[n1:]))))
        # Early-time effective omega_c at a_star = a2[0] (actually evaluate directly at a_min)
        _, Oc_s, Ode_s, _, E2_s = eval_ide_background(
            np.array([a_min]), wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
            a_on=a_on, xi1=xi1, z_t=z_t, n_rk=800
        )
        if float(Oc_s[0]) <= 0.0 or float(Ode_s[0]) < 0.0 or float(E2_s[0]) <= 0.0:
            return None, None, None
        wc_early = float(h ** 2 * (a_min ** 3) * Oc_s[0])
        wm_early = wb + wc_early + MNU_DEFAULT / 93.14
        return I1 + I2, wc_early, wm_early

    def evaluate(self, wb, wc, h, alpha=1.0, kernel='Qc', xi=0.0, w=-1.0, wa=0.0,
                 a_on=0.0, xi1=None, z_t=None,
                 cmb_mode='Plc4D', c_ede_wc=0.0,
                 check_positivity=True, allow_neg_de_early=False,
                 need_cmb=True, need_bao=True, need_sn=True,
                 exact_sn=True, return_details=False):
        """Evaluate (chi2_cmb, chi2_bao, chi2_sn) for a flat FLRW dark-sector model.

        Returns (1e10, 1e10, 1e10) if background violates positivity or bounds.
        """
        if wb < 0.015 or wb > 0.032 or wc < 0.02 or wc > 0.35 or h < 0.50 or h > 0.95:
            return (1e10, 1e10, 1e10) if not return_details else None
        Ob0 = wb / h ** 2
        Oc0 = wc / h ** 2
        Onu0 = (MNU_DEFAULT / 93.14) / h ** 2
        Or0 = OMEGA_R_REL / h ** 2
        if 1.0 - Ob0 - Oc0 - Onu0 - Or0 <= 0.01:
            return (1e10, 1e10, 1e10) if not return_details else None

        # Pre-check positivity at a few key points + z_star ~ 1090
        if check_positivity and abs(xi) + (abs(xi1) if xi1 is not None else 0.0) > 1e-12:
            a_chk = np.geomspace(1.0 / 1095.0, 1.0, 80)
            _, Oc_c, Ode_c, _, E2_c = eval_ide_background(
                a_chk, wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
                a_on=a_on, xi1=xi1, z_t=z_t, n_rk=600
            )
            if np.any(Oc_c <= 0.0) or np.any(E2_c <= 0.0):
                return (1e10, 1e10, 1e10) if not return_details else None
            if (not allow_neg_de_early) and np.any(Ode_c < 0.0):
                return (1e10, 1e10, 1e10) if not return_details else None

        # Low-z expansion history for BAO & SN (skip if only CMB needed? CMB needs high-z only, wait keep if return_details)
        if need_bao or need_sn or return_details:
            E_low, chi_low = self._compute_chi_low_and_E(wb, wc, h, kernel, xi, w, wa, a_on, xi1, z_t)
            if E_low is None:
                return (1e10, 1e10, 1e10) if not return_details else None
        else:
            E_low = chi_low = None

        chi2_cmb = 0.0
        wc_early = wc
        wm_early = wb + wc + MNU_DEFAULT / 93.14
        I_star = rs_star = theta_100 = R_shift = l_A = z_star = np.nan

        if need_cmb or need_bao or return_details:
            # Early-time effective wc at recombination (fixed-point 2-step for z_star)
            z_star_guess = z_star_hu_sugiyama(wb, wb + wc, calibrate_planck18=True)
            if need_cmb or return_details:
                I_star, wc_early, wm_early = self._compute_chi_star(
                    z_star_guess, wb, wc, h, kernel, xi, w, wa, a_on, xi1, z_t
                )
                if I_star is None or wc_early <= 0.01 or wc_early > 0.35:
                    return (1e10, 1e10, 1e10) if not return_details else None
                z_star = z_star_hu_sugiyama(wb, wb + wc_early, calibrate_planck18=True)
                if abs(z_star - z_star_guess) > 0.2:
                    I_star, wc_early, wm_early = self._compute_chi_star(
                        z_star, wb, wc, h, kernel, xi, w, wa, a_on, xi1, z_t
                    )
                    if I_star is None or wc_early <= 0.01 or wc_early > 0.35:
                        return (1e10, 1e10, 1e10) if not return_details else None
                chi_star_mpc = (C_KM_S / (100.0 * h)) * I_star
                rs_star = rs_star_planck_calibrated(wb, wb + wc_early, z_star, n_grid=600) * alpha
                theta_100 = 100.0 * rs_star / chi_star_mpc
                R_shift = (np.sqrt(wm_early) / h) * I_star
                l_A = np.pi * chi_star_mpc / rs_star
                if cmb_mode == 'Plc4D':
                    rp = np.array([theta_100, wb, wc_early]) - self.plc4_obs
                    chi2_cmb = float(rp @ self.plc4_inv @ rp)
                elif cmb_mode == 'Plc4D_EDE':
                    wc_target_shift = c_ede_wc * self.plc4_obs[2] * (1.0 / alpha - 1.0)
                    rp = np.array([theta_100, wb, wc_early - wc_target_shift]) - self.plc4_obs
                    chi2_cmb = float(rp @ self.plc4_inv @ rp)
                elif cmb_mode == 'PlcShift3D':
                    rp = np.array([R_shift, l_A, wb]) - self.shift_obs
                    chi2_cmb = float(rp @ self.shift_inv @ rp)
                elif cmb_mode == 'Plc4D_P18':
                    rp = np.array([theta_100, wb, wc_early]) - self.p18_obs
                    chi2_cmb = float(rp @ self.p18_inv @ rp)
                elif cmb_mode == 'Plc4D_P18_diag':
                    rp = np.array([theta_100, wb, wc_early]) - self.p18_obs
                    chi2_cmb = float(rp @ self.p18_diag_inv @ rp)
                elif cmb_mode == 'Plc4D_P18_nolens':
                    rp = np.array([theta_100, wb, wc_early]) - self.p18_nolens_obs
                    chi2_cmb = float(rp @ self.p18_nolens_inv @ rp)
                elif cmb_mode == 'DESI_PR4':
                    rp = np.array([theta_100, wb, wc_early]) - self.desi_pr4_obs
                    chi2_cmb = float(rp @ self.desi_pr4_inv @ rp)
                elif cmb_mode == 'Plc4D_P18_EDE':
                    wc_target_shift = c_ede_wc * self.p18_obs[2] * (1.0 / alpha - 1.0)
                    rp = np.array([theta_100, wb, wc_early - wc_target_shift]) - self.p18_obs
                    chi2_cmb = float(rp @ self.p18_inv @ rp)
                else:
                    raise ValueError(f"Unknown cmb_mode: {cmb_mode}")
            else:
                # Only need wc_early at a_min for BAO r_d!
                a_min = 1.0 / (1.0 + z_star_guess)
                _, Oc_s, Ode_s, _, E2_s = eval_ide_background(
                    np.array([a_min]), wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
                    a_on=a_on, xi1=xi1, z_t=z_t, n_rk=600
                )
                if float(Oc_s[0]) <= 0.0 or float(Ode_s[0]) < 0.0 or float(E2_s[0]) <= 0.0:
                    return (1e10, 1e10, 1e10)
                wc_early = float(h ** 2 * (a_min ** 3) * Oc_s[0])
                if wc_early <= 0.01 or wc_early > 0.35:
                    return (1e10, 1e10, 1e10)

        DH0 = C_KM_S / (100.0 * h)
        chi2_bao = 0.0
        rd = np.nan
        if need_bao or return_details:
            rd = rd_planck_calibrated(wb, wb + wc_early) * alpha
            chi_b = np.interp(self.bao_z, self.z_grid_low, chi_low)
            E_b = np.interp(self.bao_z, self.z_grid_low, E_low)
            DM_b = DH0 * chi_b
            DH_b = DH0 / E_b
            bao_pred = np.empty(len(self.bao_z))
            for i, q in enumerate(self.bao_type):
                if q == 'DM_over_rs':
                    bao_pred[i] = DM_b[i] / rd
                elif q == 'DH_over_rs':
                    bao_pred[i] = DH_b[i] / rd
                else:
                    bao_pred[i] = (self.bao_z[i] * DM_b[i] ** 2 * DH_b[i]) ** (1.0 / 3.0) / rd
            rb = bao_pred - self.bao_obs
            chi2_bao = float(rb @ self.bao_inv @ rb)

        chi2_sn = 0.0
        if need_sn or return_details:
            chi_s = np.interp(self.sn_zHD, self.z_grid_low, chi_low)
            dL = (1.0 + self.sn_zHEL) * DH0 * chi_s
            if self.sn_mode == 'pp1657_SH0ES':
                mu = np.empty(self.sn_n)
                m_nc = self._sn_nc_mask
                mu[m_nc] = 5.0 * np.log10(dL[m_nc]) + 25.0
                mu[self.sn_iscal] = self.sn_ceph[self.sn_iscal]
                rsn = self.sn_mb - mu
            elif self.sn_mode == 'pp1580_unanch':
                mu = 5.0 * np.log10(dL) + 25.0
                rsn = self.sn_mb - mu
            else:
                mu = 5.0 * np.log10(dL) + 25.0
                rsn = self.sn_mb - mu - self.MB_mean
            chi2_sn = float(rsn @ (self.sn_M @ rsn))

        if not return_details:
            return chi2_cmb, chi2_bao, chi2_sn
        return {
            'chi2_cmb': chi2_cmb,
            'chi2_bao': chi2_bao,
            'chi2_sn': chi2_sn,
            'chi2_tot': chi2_cmb + chi2_bao + chi2_sn,
            'Om0': float(Ob0 + Oc0 + Onu0),
            'Om_early': float((wb + wc_early + MNU_DEFAULT / 93.14) / h ** 2),
            'wc_early': float(wc_early),
            'dOm_Q': float((wc_early - wc) / h ** 2),
            'H0': float(h * 100.0),
            'rd': float(rd),
            'rs_star': float(rs_star),
            'z_star': float(z_star),
            'I_star': float(I_star),
            'theta_100': float(theta_100),
            'R': float(R_shift),
            'l_A': float(l_A),
        }

    def chi2_fs8(self, fs8_pred):
        """Optional SDSS DR16 LRG+QSO f*sigma8(z) chi2 at z = [0.38, 0.51, 0.698, 1.48]."""
        r = np.asarray(fs8_pred) - self.fs8_obs
        return float(r @ self.fs8_inv @ r)
