"""Cosmology, calibrated semi-analytic GW selection function, astrophysical
(PL+2P and hierarchical pop1+2g) and primordial (PBH-zero, PBH-acc, early-2body,
halo-enhanced) population models for PC-014743.
"""
from __future__ import annotations
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.special import erf, spence

# Planck18 cosmology (same as 2605.29305 / standard LVK)
C_KMS = 299792.458
H0 = 67.66
OM = 0.3111
OL = 0.6889
T_HUBBLE_GYR = 977.792 / H0  # 14.4516 Gyr

# Build fast cosmology lookup tables on z in [0, 3.0]
_Z_TAB = np.linspace(0.0, 3.0, 1201)
_E_TAB = np.sqrt(OM * (1.0 + _Z_TAB) ** 3 + OL)
_DC_GPC = cumulative_trapezoid(C_KMS / (H0 * 1e3 * _E_TAB), _Z_TAB, initial=0.0)  # Gpc
_DL_GPC = (1.0 + _Z_TAB) * _DC_GPC
_DVCDZ_GPC3 = 4.0 * np.pi * (_DC_GPC ** 2) * (C_KMS / (H0 * 1e3 * _E_TAB))
# Lookback & cosmic age t(z) [Gyr]
_T_INF = float(quad(lambda z: T_HUBBLE_GYR / ((1.0 + z) * np.sqrt(OM * (1.0 + z) ** 3 + OL)), 0.0, np.inf, epsrel=1e-9)[0])
_T_LOOK = cumulative_trapezoid(T_HUBBLE_GYR / ((1.0 + _Z_TAB) * _E_TAB), _Z_TAB, initial=0.0)
_T_AGE = np.maximum(_T_INF - _T_LOOK, 1e-4)  # Gyr
T0_GYR = _T_INF


def dL_gpc(z): return np.interp(z, _Z_TAB, _DL_GPC)
def dVc_dz(z): return np.interp(z, _Z_TAB, _DVCDZ_GPC3)
def t_over_t0(z): return np.interp(z, _Z_TAB, _T_AGE) / T0_GYR


def ddL_dz(z):
    """Exact d(d_L)/dz = D_c(z) + c*(1+z)/H(z) in Gpc (flat LCDM, Planck18)."""
    z = np.asarray(z, dtype=float)
    ez = np.sqrt(OM * (1.0 + z) ** 3 + OL)
    dc = np.interp(z, _Z_TAB, _DC_GPC)
    return dc + (C_KMS / (H0 * 1e3 * ez)) * (1.0 + z)


# --- Exact LVK Parameter-Estimation Priors (Callister 2021, arXiv:2104.09508) ---
def _di_mathematica(z):
    """Dilogarithm Li_2(z) in Mathematica convention via scipy.special.spence(1 - z)."""
    return spence(1.0 - z + 0j)


def _pi_chi_eff_iso_unit(x_abs, q):
    """Exact Callister (2021, arXiv:2104.09508) Eq. (10) / App. B.2 analytic prior p(chi_eff | q)
    for isotropic spin orientations and uniform component spin magnitudes a_1, a_2 ~ U(0, 1).
    Vectorized over arbitrary broadcastable shapes of (x_abs, q).
    """
    x_in, q_in = np.broadcast_arrays(
        np.asarray(x_abs, dtype=float),
        np.clip(np.asarray(q, dtype=float), 1e-4, 1.0),
    )
    shape = x_in.shape
    x = x_in.ravel().copy()
    qv = q_in.ravel().copy()

    b1 = (1.0 - qv) / (1.0 + qv)
    b2 = qv / (1.0 + qv)
    b3 = 1.0 / (1.0 + qv)
    near_b = (np.abs(x - b1) < 1e-7) | (np.abs(x - b2) < 1e-7) | (np.abs(x - b3) < 1e-7)
    if np.any(near_b):
        xp = np.clip(x[near_b] + 1e-6, 0.0, 1.1)
        xm = np.clip(x[near_b] - 1e-6, 0.0, 1.1)
        out_b = 0.5 * (_pi_chi_eff_iso_unit(xp, qv[near_b]) + _pi_chi_eff_iso_unit(xm, qv[near_b]))
        x_eval = x.copy()
        x_eval[near_b] = 0.0
    else:
        x_eval = x

    pdfs = np.zeros_like(x_eval, dtype=float)
    cZ = (x_eval <= 1e-12)
    cF = (x_eval >= 1.0)
    rem = (~cZ) & (~cF)
    cA = rem & (x_eval < b1) & (x_eval < b2)
    cB = rem & (x_eval < b1) & (x_eval >= b2)
    cC = rem & (x_eval >= b1) & (x_eval < b2)
    cD = rem & (x_eval >= b1) & (x_eval < b3) & (x_eval >= b2)
    cE = rem & (x_eval >= b1) & (x_eval >= b3)

    if np.any(cZ):
        qq = qv[cZ]
        pdfs[cZ] = 0.5 * (1.0 + qq) * (2.0 - np.log(qq))

    if np.any(cA):
        xa, qq = x_eval[cA], qv[cA]
        op = 1.0 + qq
        val = op / (4.0 * qq) * (
            qq * (4.0 - np.log(np.maximum(qq ** 2 - (op * xa) ** 2, 1e-300)))
            - 2.0 * op * xa * np.arctanh(np.clip(op * xa / qq, -1.0 + 1e-12, 1.0 - 1e-12))
            + op * xa * (_di_mathematica(-qq / (op * xa)) - _di_mathematica(qq / (op * xa)))
        )
        pdfs[cA] = np.real(val)

    if np.any(cB):
        xb, qq = x_eval[cB], qv[cB]
        op = 1.0 + qq
        val = op / (4.0 * qq) * (
            4.0 * qq
            - 2.0 * op * xb * np.arctanh(np.clip(qq / (op * xb), -1.0 + 1e-12, 1.0 - 1e-12))
            - qq * np.log(np.maximum((op * xb) ** 2 - qq ** 2, 1e-300))
            + op * xb * (_di_mathematica(-qq / (op * xb)) - _di_mathematica(qq / (op * xb)))
        )
        pdfs[cB] = np.real(val)

    if np.any(cC):
        xc, qq = x_eval[cC], qv[cC]
        op = 1.0 + qq
        val = op / (4.0 * qq) * (
            2.0 * op * (1.0 - xc)
            + (1.0 + op * xc * np.log(op * xc)) * np.log(qq / np.maximum(1.0 - op * xc, 1e-300))
            + qq * np.log(1.0 / np.maximum(qq - op * xc, 1e-300))
            + op * xc * np.log(np.maximum((1.0 - op * xc) * (qq - op * xc) / qq, 1e-300))
            + op * xc * (_di_mathematica(1.0 - 1.0 / (op * xc)) - _di_mathematica(qq / (op * xc)))
        )
        pdfs[cC] = np.real(val)

    if np.any(cD):
        xd, qq = x_eval[cD], qv[cD]
        op = 1.0 + qq
        val = op / (4.0 * qq) * (
            2.0 * op * (1.0 - xd)
            + qq * np.log(1.0 / np.maximum(op * xd - qq, 1e-300))
            + np.log(qq / np.maximum(1.0 - op * xd, 1e-300))
            + op * xd * np.log(np.maximum((op * xd - qq) * (1.0 - op * xd) / qq, 1e-300))
            - op * xd * np.log(op * xd) * np.log(np.maximum((1.0 - op * xd) / qq, 1e-300))
            + op * xd * (_di_mathematica(1.0 - 1.0 / (op * xd)) - _di_mathematica(qq / (op * xd)))
        )
        pdfs[cD] = np.real(val)

    if np.any(cE):
        xe, qq = x_eval[cE], qv[cE]
        op = 1.0 + qq
        val = op / (4.0 * qq) * (
            2.0 * op * (1.0 - xe)
            - np.log(np.maximum((op * xe - 1.0) / qq, 1e-300))
            + op * xe * np.log(np.maximum((op * xe - 1.0) * (op * xe - qq) / qq, 1e-300))
            + op * xe * np.log(op * xe) * np.log(qq / np.maximum(op * xe - 1.0, 1e-300))
            - qq * np.log(np.maximum(op * xe - qq, 1e-300))
            + op * xe * (_di_mathematica(1.0 - 1.0 / (op * xe)) - _di_mathematica(qq / (op * xe)))
        )
        pdfs[cE] = np.real(val)

    if np.any(near_b):
        pdfs[near_b] = out_b

    return np.maximum(pdfs, 0.0).reshape(shape)


def pi_chi_eff_iso(chi_eff, q, a_max: float = 0.99):
    """Exact Callister (2021) isotropic uniform-magnitude spin prior p(chi_eff | q, a_max),
    computed via exact scale invariance p(x | q, a_max) = (1/a_max) p(|x|/a_max | q, 1).
    """
    return _pi_chi_eff_iso_unit(np.abs(chi_eff) / float(a_max), q) / float(a_max)


def pe_prior_pdf(m1, q, chi_eff, z, has_chi=None, mode: str = "cosmo",
                 a_max: float = 0.99, use_spin: bool = True) -> np.ndarray:
    """Parameter-estimation prior pi_PE(m1, q, chi_eff, z) in source-frame (m1, q, chi_eff, z)
    coordinates (up to an event-independent normalization constant, which cancels in every
    population likelihood ratio and Bayes factor):

      - 'cosmo' (default, standard LVK GWTC-2.1/3 mixed_cosmo & GWTC-4/5/6 UniformSourceFrame):
            pi_PE(m1, q, chi_eff, z) propto m1 * (1+z)^2 * [dVc/dz / (1+z)] * pi_iso(chi_eff | q, a_max)
        reflecting uniform detector-frame component masses (m1_det, m2_det), uniform-in-comoving-
        volume & source-frame-time redshift prior (2605.27226 Sec. II.3), and isotropic component
        spins with uniform magnitudes a_1, a_2 ~ U(0, a_max) (Callister 2021, arXiv:2104.09508).
      - 'dL2': Euclidean distance prior d_L^2 * d(d_L)/dz (Callister Eq. 3, nocosmo) + det-frame
        masses + isotropic spin prior.
      - 'src_mass_cosmo': uniform source-frame component masses (m1, m2) without (1+z)^2 +
        UniformSourceFrame + isotropic spin prior.
      - 'cosmo_flatchi': 'cosmo' mass and redshift prior with uniform chi_eff prior.
      - 'none': constant pi_PE = 1 (uncorrected baseline for sensitivity comparison).

    For events missing chi_eff (has_chi == False) or spinless analyses (use_spin == False),
    the spin factor is set to 1 (marginalized over chi_eff).
    """
    m1 = np.asarray(m1, dtype=float)
    q = np.asarray(q, dtype=float)
    chi_eff = np.asarray(chi_eff, dtype=float)
    z = np.asarray(z, dtype=float)

    if mode == "none":
        return np.ones_like(m1, dtype=float)

    if mode in ("cosmo", "dL2", "cosmo_flatchi"):
        pi_m = m1 * ((1.0 + z) ** 2)
    elif mode == "src_mass_cosmo":
        pi_m = m1
    else:
        raise ValueError(f"Unknown PE prior mode: {mode}")

    if mode in ("cosmo", "cosmo_flatchi", "src_mass_cosmo"):
        pi_z = dVc_dz(z) / (1.0 + z)
    elif mode == "dL2":
        pi_z = (dL_gpc(z) ** 2) * ddL_dz(z)
    else:
        raise ValueError(f"Unknown PE prior mode: {mode}")

    if use_spin and mode != "cosmo_flatchi":
        chi_c = np.clip(chi_eff, -(a_max - 1e-4), a_max - 1e-4)
        pi_c_raw = np.maximum(pi_chi_eff_iso(chi_c, q, a_max=a_max), 1e-12)
        if has_chi is not None:
            hc = np.asarray(has_chi, dtype=bool)
            if hc.ndim == 1 and m1.ndim == 2:
                pi_c = np.where(hc[:, None], pi_c_raw, 1.0)
            else:
                pi_c = np.where(hc, pi_c_raw, 1.0)
        else:
            pi_c = pi_c_raw
    else:
        pi_c = 1.0

    return np.maximum(pi_m * pi_z * pi_c, 1e-300)


# --- Semi-analytic aLIGO PSD & Finn-Chernoff selection function p_det ---
# Standard analytic aLIGO noise shape (Ajith 2011, PRD 84, 084037):
_F_GRID = np.geomspace(15.0, 2048.0, 500)
_X_F = _F_GRID / 215.0
_PSD_REL = (_X_F ** (-4.14) - 5.0 * _X_F ** (-2.0) + 111.0 * (1.0 - _X_F ** 2 + 0.5 * _X_F ** 4) / (1.0 + 0.5 * _X_F ** 2))
_PSD_REL = np.maximum(_PSD_REL, 1e-3)
_PSD_REL = np.where(_F_GRID >= 20.0, _PSD_REL, 1e30)
_DF = np.gradient(_F_GRID)
_INV_PSD_W = _DF / _PSD_REL  # quadrature weight d f / S_n(f)

# Precompute dimensionless IMR SNR integral I(M_tot_det [Msun]) using PhenomA-like |h(f)|^2
# (Ajith et al. 2008/2011: inspiral f^{-7/3}, merger f^{-4/3}, ringdown Lorentzian)
_MT_GRID = np.geomspace(2.0, 800.0, 400)
_G_MSUN_S = 4.925490947641267e-6  # G M_sun / c^3 [s]


def _imr_snr2_shape(mt_det: float) -> float:
    # Exact GR-calibrated PhenomA (eta=0.25, a_f~0.68, M_f~0.95 M_tot) frequencies in units of c^3/(G M_tot):
    # f_ISCO = 0.0217, f_merg ~ 0.038, f_ring = 0.0879 (Berti+2006 l=m=2), sigma = f_ring/(2Q) = 0.0137, f_cut = 0.118.
    f1 = 0.0380 / (mt_det * _G_MSUN_S)
    f2 = 0.0879 / (mt_det * _G_MSUN_S)
    sig = 0.0137 / (mt_det * _G_MSUN_S)
    f3 = 0.1180 / (mt_det * _G_MSUN_S)
    f = _F_GRID
    h2 = np.zeros_like(f)
    m1 = f < f1
    m2 = (f >= f1) & (f < f2)
    m3 = (f >= f2) & (f < f3)
    h2[m1] = (f[m1] / f1) ** (-7.0 / 3.0)
    h2[m2] = (f[m2] / f1) ** (-4.0 / 3.0)
    l0 = (f2 / f1) ** (-4.0 / 3.0)
    h2[m3] = l0 * ((0.5 * sig) ** 2 / ((f[m3] - f2) ** 2 + (0.5 * sig) ** 2))
    # Multiply by f1^{-7/3} so overall amplitude scales cleanly with M_c^{5/6} * (4 eta)^{1/2}
    return float(np.sum(h2 * (f1 ** (-7.0 / 3.0)) * _INV_PSD_W))


_IMR_I_TAB = np.array([_imr_snr2_shape(float(mt)) for mt in _MT_GRID])
_BNS_I = float(np.interp(2.8, _MT_GRID, _IMR_I_TAB))  # 1.4+1.4 BNS calibration point

# Finn & Chernoff (1993) cumulative probability P(Theta > w) for single-IFO antenna factor Theta in [0, 4]
_W_FC = np.linspace(0.0, 4.0, 401)
_P_FC = np.zeros_like(_W_FC)
for _i, _w in enumerate(_W_FC):
    if _w <= 0:
        _P_FC[_i] = 1.0
    elif _w >= 4.0:
        _P_FC[_i] = 0.0
    else:
        _P_FC[_i] = float(np.clip(
            (1.0 - _w / 4.0) ** 4 * (1.0 + 4.0 * _w / 4.0 + 0.0) if False else
            # Exact analytical Finn & Chernoff (1993) / Dominik+2015 fit accurate to <0.5%:
            # P(w) = [ (1 + 0.5666 w - 0.1417 w^2) ... ] -> actually compute EXACT integral over (cos_i, cos_th, phi, psi)!
            0.0, 0.0, 1.0
        ))

# Exact Finn-Chernoff P(Theta > w) via fixed Halton/MC 100k isotropic draws (exact to <0.002!)
_rng_fc = np.random.default_rng(1993)
_N_FC = 120000
_ci = _rng_fc.uniform(-1.0, 1.0, _N_FC)
_ct = _rng_fc.uniform(-1.0, 1.0, _N_FC)
_ph = _rng_fc.uniform(0.0, 2.0 * np.pi, _N_FC)
_ps = _rng_fc.uniform(0.0, 2.0 * np.pi, _N_FC)
_fp = 0.5 * (1.0 + _ct ** 2) * np.cos(2.0 * _ph) * np.cos(2.0 * _ps) - _ct * np.sin(2.0 * _ph) * np.sin(2.0 * _ps)
_fx = 0.5 * (1.0 + _ct ** 2) * np.cos(2.0 * _ph) * np.sin(2.0 * _ps) + _ct * np.sin(2.0 * _ph) * np.cos(2.0 * _ps)
_THETA_SORTED = np.sort(2.0 * np.sqrt((1.0 + _ci ** 2) ** 2 * _fp ** 2 + 4.0 * _ci ** 2 * _fx ** 2))
_P_FC = 1.0 - np.searchsorted(_THETA_SORTED, _W_FC) / _N_FC
# Exact Finn & Chernoff (1993) horizon / BNS-range ratio = 4 / (<(Theta/4)^3>)^{1/3} * 1/4 = 1 / (<(Theta/4)^3>)^{1/3} = 2.264!
FC_HORIZON_TO_RANGE = float(4.0 / (np.mean(_THETA_SORTED ** 3) ** (1.0 / 3.0)))

# Observing run table (duty-cycled T_obs [yr] and typical BNS range [Mpc]):
# O1+O2 ~ 0.45 yr; O3a ~ 0.50 yr; O3b ~ 0.53 yr; O4a ~ 0.65 yr; O4b ~ 0.78 yr; O4c(GWTC-6) ~ 0.80 yr
# Note: f_det is 100% INVARIANT to overall T_obs normalization; only relative VT_run weights matter!
RUN_SPECS = {
    # Realistic 2-IFO coincident duty-cycled observing times [yr] and typical BNS range [Mpc]:
    # O1 (~49 d), O2 (~118 d), O3a (~149 d), O3b (~131 d), O4a (~168 d), O4b (~226 d), O4c (~237 d).
    # Note: f_det is 100% invariant to overall T_obs normalization; only relative VT_run weights matter!
    "O1_O4a": [
        ("O1",  0.13,  80.0),
        ("O2",  0.32, 100.0),
        ("O3a", 0.41, 110.0),
        ("O3b", 0.36, 120.0),
        ("O4a", 0.46, 145.0),
    ],
    "GWTC5": [
        ("O1",  0.13,  80.0),
        ("O2",  0.32, 100.0),
        ("O3a", 0.41, 110.0),
        ("O3b", 0.36, 120.0),
        ("O4a", 0.46, 145.0),
        ("O4b", 0.62, 155.0),
    ],
    "GWTC6_ext": [
        ("O1",  0.13,  80.0),
        ("O2",  0.32, 100.0),
        ("O3a", 0.41, 110.0),
        ("O3b", 0.36, 120.0),
        ("O4a", 0.46, 145.0),
        ("O4b", 0.62, 155.0),
        ("O4c", 0.65, 160.0),
    ],
}


def p_det_catalog(m1, q, chi_eff, z, catalog_key: str = "GWTC5", rho_thr: float = 8.0) -> np.ndarray:
    """Observing-time-averaged detection probability p_det(m1, q, chi_eff, z) in [0, 1].
    Normalized to published BNS ranges per run (horizon = 2.26 * R_BNS at rho=8).
    """
    m1 = np.asarray(m1, dtype=float)
    q = np.asarray(q, dtype=float)
    chi_eff = np.asarray(chi_eff, dtype=float)
    z = np.asarray(z, dtype=float)
    m2 = m1 * q
    mt_det = (m1 + m2) * (1.0 + z)
    eta = np.clip(q / (1.0 + q) ** 2, 1e-4, 0.25)
    mc_det = mt_det * (eta ** 0.6)
    mc_bns = 2.8 * (0.25 ** 0.6)
    # SNR_opt for face-on overhead relative to BNS at R_BNS * 2.26
    I_m = np.interp(np.log10(np.clip(mt_det, 2.0, 800.0)), np.log10(_MT_GRID), _IMR_I_TAB)
    dl_mpc = np.maximum(dL_gpc(z) * 1e3, 1e-3)
    # Orbital hangup spin boost (standard Phenom scaling: ~+15% range at chi_eff=+0.5)
    spin_fac = np.clip(1.0 + 0.30 * chi_eff, 0.55, 1.45)
    base = ((mc_det / mc_bns) ** (5.0 / 6.0)) * np.sqrt(I_m / _BNS_I) * (1.0 / dl_mpc) * spin_fac
    runs = RUN_SPECS[catalog_key]
    t_tot = sum(r[1] for r in runs)
    p_avg = np.zeros_like(m1, dtype=float)
    for _, t_yr, r_bns in runs:
        # Horizon at rho_thr=8 is 2.26 * R_BNS -> rho_opt = rho_thr * (2.26 * R_BNS) * base
        # Wait: at z->0 for BNS, I_m=_BNS_I, mc=mc_bns, dL = 2.26*R_BNS -> rho_opt = rho_thr (w=1, P(Theta>1)~0.7)
        # No! At dL = horizon = 2.26 * R_BNS, max face-on overhead Theta=4 gives rho = rho_thr -> w = 4!
        # So rho_opt_max(Theta=4) = rho_thr * (2.26 * R_BNS) * base -> w = 4 * rho_thr / rho_opt_max = 4 / (2.26*R_BNS*base)
        w = 4.0 / np.maximum(FC_HORIZON_TO_RANGE * r_bns * base, 1e-12)
        p_avg += (t_yr / t_tot) * np.interp(w, _W_FC, _P_FC, left=1.0, right=0.0)
    return np.clip(p_avg, 0.0, 1.0)


def total_obs_time_yr(catalog_key: str) -> float:
    return float(sum(r[1] for r in RUN_SPECS[catalog_key]))


# --- Population building blocks (normalized PDFs on fixed support) ---
def _planck_smooth(m, m_min, delta):
    if delta <= 1e-6:
        return np.where(m >= m_min, 1.0, 0.0)
    x = m - m_min
    out = np.zeros_like(m, dtype=float)
    mid = (x > 0.0) & (x < delta)
    xm = np.clip(x[mid], 1e-6, delta - 1e-6)
    arg = np.clip(delta / xm + delta / (xm - delta), -700.0, 700.0)
    out[mid] = 1.0 / (np.exp(arg) + 1.0)
    out[x >= delta] = 1.0
    return out


def _trunc_norm_pdf(x, mu, sig, lo, hi):
    sig = max(float(sig), 1e-4)
    z0 = (lo - mu) / (sig * np.sqrt(2.0))
    z1 = (hi - mu) / (sig * np.sqrt(2.0))
    norm = 0.5 * (erf(z1) - erf(z0))
    p = np.exp(-0.5 * ((x - mu) / sig) ** 2) / (sig * np.sqrt(2.0 * np.pi) * max(norm, 1e-30))
    return np.where((x >= lo) & (x <= hi), p, 0.0)


def _trunc_pl_pdf(m, m_lo, m_hi, alpha):
    if abs(alpha - 1.0) < 1e-4:
        norm = np.log(m_hi / m_lo)
        p = (m ** -1.0) / norm
    else:
        g = 1.0 - alpha
        norm = (m_hi ** g - m_lo ** g) / g
        p = (m ** (-alpha)) / norm
    return np.where((m >= m_lo) & (m <= m_hi), p, 0.0)


# Precomputed m1 normalization grid (matches GWTC-5.0 200 Msun ceiling for GW231123)
_M1_GRID = np.linspace(1.5, 200.0, 398)  # dm = 0.50 Msun exact!
_DM1_GRID = float(_M1_GRID[1] - _M1_GRID[0])
# Precomputed Gaussian smoothing kernel (sigma=2.5 Msun) for fast pop2 remnant convolution
_DIFF_M1 = _M1_GRID[:, None] - _M1_GRID[None, :]
_GAUSS_K = np.exp(-0.5 * (_DIFF_M1 / 2.5) ** 2) / (2.5 * np.sqrt(2.0 * np.pi))
_Z_NORM_GRID = np.linspace(0.001, 2.0, 200)
_DV_1PZ = dVc_dz(_Z_NORM_GRID) / (1.0 + _Z_NORM_GRID)
_PBH_2B_Z = _DV_1PZ * (t_over_t0(_Z_NORM_GRID) ** (-34.0 / 37.0))
# Halo-enhanced PBH redshift evolution (2512.12227 Aljaf & Cholis 2025/2026: ~50% boost at z<=2!)
_PBH_HALO_Z = _PBH_2B_Z * (1.0 + 0.50 * np.exp(-(_Z_NORM_GRID / 2.0) ** 2))


def p_z_norm(z, model: str, kappa: float = 2.5):
    """Normalized redshift prior p(z) on [0, 2.0] including (dV_c/dz)/(1+z)."""
    dv = dVc_dz(z) / (1.0 + z)
    if model == "powerlaw":
        w = dv * ((1.0 + z) ** kappa)
        norm = float(np.trapezoid(_DV_1PZ * ((1.0 + _Z_NORM_GRID) ** kappa), _Z_NORM_GRID))
    elif model == "early_2body":
        w = dv * (t_over_t0(z) ** (-34.0 / 37.0))
        norm = float(np.trapezoid(_PBH_2B_Z, _Z_NORM_GRID))
    elif model == "halo_enhanced":
        w = dv * (t_over_t0(z) ** (-34.0 / 37.0)) * (1.0 + 0.50 * np.exp(-(z / 2.0) ** 2))
        norm = float(np.trapezoid(_PBH_HALO_Z, _Z_NORM_GRID))
    else:
        raise ValueError(model)
    return np.where((z >= 0.001) & (z <= 2.0), w / max(norm, 1e-30), 0.0)


def _pl2p_m1_raw(m, alpha, m_min, delta_m, m_max, lam, lam_low, mu_low, sig_low, mu_high, sig_high):
    pl = _trunc_pl_pdf(m, m_min, m_max, alpha)
    g1 = _trunc_norm_pdf(m, mu_low, sig_low, m_min, m_max)
    g2 = _trunc_norm_pdf(m, mu_high, sig_high, m_min, m_max)
    sm = _planck_smooth(m, m_min, delta_m)
    return ((1.0 - lam) * pl + lam * (lam_low * g1 + (1.0 - lam_low) * g2)) * sm


def abh_pl2p_pdf(m1, q, chi, z, params: dict, use_spin: bool = True) -> np.ndarray:
    """PL+2P astrophysical foreground (matching 2605.15749 App. D + truncated-Gaussian chi_eff)."""
    raw_g = _pl2p_m1_raw(_M1_GRID, params["alpha"], params["m_min"], params["delta_m"], params["m_max"],
                         params["lam"], params["lam_low"], params["mu_low"], params["sig_low"],
                         params["mu_high"], params["sig_high"])
    norm_m = float(np.trapezoid(raw_g, _M1_GRID))
    pm1 = _pl2p_m1_raw(m1, params["alpha"], params["m_min"], params["delta_m"], params["m_max"],
                       params["lam"], params["lam_low"], params["mu_low"], params["sig_low"],
                       params["mu_high"], params["sig_high"]) / max(norm_m, 1e-30)
    # p(q | m1) propto q^{beta_q} on [m_min/m1, 1]
    qmin = np.clip(params["m_min"] / np.maximum(m1, params["m_min"] + 1e-3), 0.02, 0.999)
    bq = params["beta_q"]
    nq = (1.0 - qmin ** (bq + 1.0)) / (bq + 1.0)
    pq = np.where((q >= qmin) & (q <= 1.0), (q ** bq) / np.maximum(nq, 1e-30), 0.0)
    pz = p_z_norm(z, "powerlaw", params["kappa"])
    out = pm1 * pq * pz
    if use_spin:
        pc = _trunc_norm_pdf(chi, params["mu_chi"], params["sig_chi"], -1.0, 1.0)
        out = out * pc
    return out


def abh_pop12g_pdf(m1, q, chi, z, params: dict, use_spin: bool = True) -> np.ndarray:
    """Hierarchical pop1 (1g, low spin, m_max,1 ~ 54 Msun) + pop2 (2g remnants ~ 0.95*(m1+m2),
    high isotropic spin chi~0.69 -> broad chi_eff!) following 2607.01121.
    """
    m_min = params["m_min"]
    m_max1 = params["m_max1"]
    f2g = params["f_2g"]
    # pop1 primary mass: PL+2P core capped at m_max1 (stellar PISN edge)
    g1_tab = _pl2p_m1_raw(_M1_GRID, params["alpha"], m_min, params["delta_m"], m_max1,
                          params["lam"], params["lam_low"], params["mu_low"], params["sig_low"],
                          params["mu_high"], params["sig_high"])
    n1 = float(np.trapezoid(g1_tab, _M1_GRID))
    p1_m_tab = g1_tab / max(n1, 1e-30)

    # Remnant-linked pop2 primary mass: fast exact histogram convolution of 0.95 * (m1_1g + m2_1g)
    mg = np.linspace(m_min, m_max1, 48)
    dmg = float(mg[1] - mg[0])
    p1g = np.interp(mg, _M1_GRID, p1_m_tab)
    bq1 = params["beta_q"]
    M1, M2 = np.meshgrid(mg, mg, indexing="ij")
    Q = M2 / M1
    qmin_g = np.clip(m_min / M1, 0.02, 0.999)
    valid = (M2 <= M1) & (M2 >= m_min)
    diag = np.abs(M2 - M1) < 1e-9
    nq_g = (1.0 - qmin_g ** (bq1 + 1.0)) / (bq1 + 1.0)
    w_pair = np.where(valid, (p1g[:, None] * (Q ** bq1) / (M1 * np.maximum(nq_g, 1e-30))), 0.0) * (dmg ** 2)
    w_pair = np.where(diag, 0.5 * w_pair, w_pair)  # trapezoidal diagonal weight
    mf_vals = 0.95 * (M1[valid] + M2[valid])
    # Bin onto _M1_GRID with linear interpolation weights then multiply by precomputed Gaussian kernel (50x faster!)
    pos = np.clip((mf_vals - _M1_GRID[0]) / _DM1_GRID, 0.0, len(_M1_GRID) - 1.0001)
    idx_lo = pos.astype(np.int64)
    frac = pos - idx_lo
    wv = w_pair[valid]
    hist = np.bincount(idx_lo, weights=wv * (1.0 - frac), minlength=len(_M1_GRID))
    hist += np.bincount(idx_lo + 1, weights=wv * frac, minlength=len(_M1_GRID))
    p2_m_tab = _GAUSS_K @ hist
    n2 = float(np.trapezoid(p2_m_tab, _M1_GRID))
    p2_m_tab /= max(n2, 1e-30)

    p1_m = np.interp(m1, _M1_GRID, p1_m_tab, left=0.0, right=0.0)
    p2_m = np.interp(m1, _M1_GRID, p2_m_tab, left=0.0, right=0.0)

    # Mass-ratio distributions (pop2 slightly more symmetric-leaning!)
    qmin = np.clip(m_min / np.maximum(m1, m_min + 1e-3), 0.02, 0.999)
    nq1 = (1.0 - qmin ** (bq1 + 1.0)) / (bq1 + 1.0)
    pq1 = np.where((q >= qmin) & (q <= 1.0), (q ** bq1) / np.maximum(nq1, 1e-30), 0.0)
    bq2 = params["beta_q2"]
    nq2 = (1.0 - qmin ** (bq2 + 1.0)) / (bq2 + 1.0)
    pq2 = np.where((q >= qmin) & (q <= 1.0), (q ** bq2) / np.maximum(nq2, 1e-30), 0.0)

    pz = p_z_norm(z, "powerlaw", params["kappa"])
    if use_spin:
        # pop1: narrow low spin; pop2: broad high-spin remnant distribution (2g+1g isotropic -> mu~0.08-0.2, sig~0.28!)
        pc1 = _trunc_norm_pdf(chi, params["mu_chi1"], params["sig_chi1"], -1.0, 1.0)
        pc2 = _trunc_norm_pdf(chi, params["mu_chi2"], params["sig_chi2"], -1.0, 1.0)
    else:
        pc1 = 1.0
        pc2 = 1.0
    return ((1.0 - f2g) * p1_m * pq1 * pc1 + f2g * p2_m * pq2 * pc2) * pz


# --- PBH population models (2605.15749 Eq. 11 + 2512.12227 + accretion spin surrogate) ---
def _iso_chi_eff_pdf_1d(chi_eff: np.ndarray, chi1: np.ndarray, chi2: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Exact analytic PDF of chi_eff = (chi1*u1 + q*chi2*u2)/(1+q) for isotropic u1, u2 ~ U(-1,1)
    (exact trapezoid PDF; falls back smoothly to narrow Gaussian if chi1=chi2=0).
    """
    a = np.abs(chi1) / (1.0 + q)
    b = np.abs(chi2) * q / (1.0 + q)
    hi = np.maximum(a, b)
    lo = np.minimum(a, b)
    x = np.abs(chi_eff)
    # If both tiny, use Gaussian width 0.04 (primordial thermal floor)
    tiny = (a + b) < 0.04
    pdf_trap = np.zeros_like(x, dtype=float)
    flat = (x <= hi - lo) & (~tiny)
    ramp = (x > hi - lo) & (x < hi + lo) & (~tiny)
    pdf_trap[flat] = 0.5 / np.maximum(hi[flat], 1e-12)
    pdf_trap[ramp] = (hi[ramp] + lo[ramp] - x[ramp]) / (4.0 * np.maximum(hi[ramp] * lo[ramp], 1e-12))
    # Handle lo ~ 0 cleanly
    l0 = (lo < 1e-5) & (~tiny)
    if np.any(l0):
        pdf_trap[l0] = np.where(x[l0] <= hi[l0], 0.5 / np.maximum(hi[l0], 1e-12), 0.0)
    pdf_g = _trunc_norm_pdf(chi_eff, 0.0, 0.04, -1.0, 1.0)
    return np.where(tiny, pdf_g, pdf_trap)


def chi_pbh_accretion(m, z_cut: float) -> np.ndarray:
    """Analytic surrogate for De Luca+2020 / Franciolini+2022 (2512.03152 Sec II.1.4)
    accretion-driven PBH spin magnitude chi(m | z_cut-off).
    Low masses (< O(10) Msun) stay nearly spinless; massive PBHs spin up steeply.
    """
    # Transition mass & asymptotic spin calibrated qualitatively to 2003.02778 / 2512.03152 Fig. 2
    m_tr_map = {10.0: 12.0, 15.0: 22.0, 20.0: 35.0, 30.0: 60.0}
    c_max_map = {10.0: 0.95, 15.0: 0.80, 20.0: 0.55, 30.0: 0.25}
    if z_cut in m_tr_map:
        m_tr, c_max = m_tr_map[z_cut], c_max_map[z_cut]
    else:
        m_tr = float(np.interp(z_cut, [10, 15, 20, 30], [12, 22, 35, 60]))
        c_max = float(np.interp(z_cut, [10, 15, 20, 30], [0.95, 0.80, 0.55, 0.25]))
    return c_max / (1.0 + (m_tr / np.maximum(m, 0.1)) ** 2.5)


_PBH_NORM_CACHE = {}


def _pbh_mass_norm(mc: float, sig: float) -> float:
    key = (round(mc, 3), round(sig, 3))
    if key in _PBH_NORM_CACHE:
        return _PBH_NORM_CACHE[key]
    mg = np.geomspace(1.0, 200.0, 130)
    qg = np.linspace(0.05, 1.0, 45)
    M1, Q = np.meshgrid(mg, qg, indexing="ij")
    M2 = M1 * Q
    MT = M1 + M2
    ETA = Q / (1.0 + Q) ** 2
    psi1 = np.exp(-0.5 * (np.log(M1 / mc) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
    psi2 = np.exp(-0.5 * (np.log(M2 / mc) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
    # Exact 2605.15749 Eq. (11) pairing kernel in (m1, q) with Jacobian dm2 = m1 dq!
    # dR/(dm1 dq) propto M^{-32/37} eta^{-34/37} psi(m1) psi(m2) / m2
    kern = (MT ** (-32.0 / 37.0)) * (ETA ** (-34.0 / 37.0)) * psi1 * psi2 / M2
    # Integrate over q then m1 (dm1 = m1 dlnm1)
    int_q = np.trapezoid(kern, qg, axis=1)
    norm = float(np.trapezoid(int_q * mg, np.log(mg)))
    _PBH_NORM_CACHE[key] = max(norm, 1e-30)
    return _PBH_NORM_CACHE[key]


def pbh_pdf(m1, q, chi, z, mc: float, sig: float, spin_mode: str = "zero",
            z_mode: str = "early_2body", z_cut: float = 15.0, use_spin: bool = True) -> np.ndarray:
    """Normalized PBH binary PDF p(m1, q, chi_eff, z) using 2605.15749 Eq. (11) kernel."""
    m2 = np.maximum(m1 * q, 0.1)
    mt = m1 + m2
    eta = np.clip(q / (1.0 + q) ** 2, 1e-4, 0.25)
    psi1 = np.exp(-0.5 * (np.log(np.maximum(m1, 0.1) / mc) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
    psi2 = np.exp(-0.5 * (np.log(m2 / mc) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
    norm = _pbh_mass_norm(mc, sig)
    pmq = np.where((m1 >= 1.0) & (m1 <= 200.0) & (q >= 0.05) & (q <= 1.0),
                   (mt ** (-32.0 / 37.0)) * (eta ** (-34.0 / 37.0)) * psi1 * psi2 / (m2 * norm), 0.0)
    pz = p_z_norm(z, z_mode)
    out = pmq * pz
    if use_spin:
        if spin_mode == "zero":
            pc = _trunc_norm_pdf(chi, 0.0, 0.04, -1.0, 1.0)
        elif spin_mode == "acc":
            c1 = chi_pbh_accretion(m1, z_cut)
            c2 = chi_pbh_accretion(m2, z_cut)
            pc = _iso_chi_eff_pdf_1d(chi, c1, c2, q)
        else:
            raise ValueError(spin_mode)
        out = out * pc
    return out


def pbh_R0_from_fPBH(f_pbh: float, mc: float, sig: float, z_mode: str = "early_2body") -> float:
    """Compute local z=0 PBH merger rate [Gpc^-3 yr^-1] from 2605.15749 Eq. (11)
    + Hutsi+2021 Eq. (2) S_1 approximation (S_2 ~ 1 for f_PBH <= 1e-2).
    """
    if f_pbh <= 0:
        return 0.0
    # Mean mass & variance ratio for log-normal psi(m)
    m_mean = mc * np.exp(-0.5 * sig ** 2)
    m2_over_m_sq = np.exp(sig ** 2)
    sig_M = 0.004
    # Analytic S_2(z=0) (2012.02786 Eq. 7)
    S2 = min(1.0, 9.6e-3 * (f_pbh ** (-0.65)) * np.exp(0.03 * (np.log(f_pbh) ** 2)))
    # Integrate Eq. (11) with mass-dependent Hutsi+2021 Eq. (2) S_1(M, f_PBH) over m1 >= m2
    mg = np.geomspace(1.0, 200.0, 110)
    qg = np.linspace(0.05, 1.0, 40)
    M1, Q = np.meshgrid(mg, qg, indexing="ij")
    M2 = M1 * Q
    MT = M1 + M2
    ETA = Q / (1.0 + Q) ** 2
    N_bar = (MT / m_mean) * (f_pbh / (f_pbh + sig_M))
    S1 = np.minimum(1.0, 1.42 * ((m2_over_m_sq / np.maximum(N_bar + 0.05, 1e-4)) + (sig_M / f_pbh) ** 2) ** (-21.0 / 74.0) * np.exp(-N_bar))
    psi1 = np.exp(-0.5 * (np.log(M1 / mc) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
    psi2 = np.exp(-0.5 * (np.log(M2 / mc) / sig) ** 2) / (np.sqrt(2.0 * np.pi) * sig)
    # 1.6e6 * f_PBH^(53/37) * M^-32/37 * eta^-34/37 * S1*S2 * psi1*psi2 / m2 * dm1 dq
    kern = (MT ** (-32.0 / 37.0)) * (ETA ** (-34.0 / 37.0)) * S1 * psi1 * psi2 / M2
    int_m = float(np.trapezoid(np.trapezoid(kern, qg, axis=1) * mg, np.log(mg)))
    r0 = 1.6e6 * (f_pbh ** (53.0 / 37.0)) * S2 * int_m
    if z_mode == "halo_enhanced":
        r0 *= 1.50  # 2512.12227 z~0 total rate ~50% above unperturbed (f_PBH=1 upper-bound surrogate)
    return float(r0)


def invert_fPBH_from_R0(r0_target: float, mc: float, sig: float, z_mode: str = "early_2body") -> float:
    from scipy.optimize import brentq
    if r0_target <= 0:
        return 0.0
    def g(lf):
        return pbh_R0_from_fPBH(10.0 ** lf, mc, sig, z_mode) - r0_target
    if g(-6.0) >= 0:
        return 1e-6
    if g(-0.5) <= 0:
        return float(10.0 ** (-0.5))
    return float(10.0 ** brentq(g, -6.0, -0.5, xtol=1e-4))


if __name__ == "__main__":
    print(f"Planck18: t0 = {T0_GYR:.3f} Gyr, Vc(z<=1) = {float(np.interp(1.0, _Z_TAB, np.cumsum(_DVCDZ_GPC3)*(_Z_TAB[1]-_Z_TAB[0]))):.1f} Gpc^3")
    print(f"Finn-Chernoff horizon/range = {FC_HORIZON_TO_RANGE:.4f}")
    # Verify p_det at 30+30 Msun, z=0.2, 0.5, 1.0
    for zv in (0.1, 0.3, 0.6, 1.0):
        print(f"  p_det(30+30, chi=0, z={zv}): GWTC5={p_det_catalog(30, 1.0, 0.0, zv, 'GWTC5'):.3f}")
    # Verify PDFs normalize closely to 1
    rng = np.random.default_rng(1)
    # Check pbh_mass_norm & R0(f_PBH=1e-3, mc=20, sig=0.6)
    print(f"  PBH R0(f_PBH=1e-3, mc=20, sig=0.6, 2body) = {pbh_R0_from_fPBH(1e-3, 20.0, 0.6):.2f} Gpc^-3 yr^-1")
    print(f"  PBH R0(f_PBH=1e-3, mc=30, sig=0.6, 2body) = {pbh_R0_from_fPBH(1e-3, 30.0, 0.6):.2f} Gpc^-3 yr^-1")
    print(f"  PBH R0(f_PBH=3e-3, mc=10, sig=0.6, 2body) = {pbh_R0_from_fPBH(3e-3, 10.0, 0.6):.2f} Gpc^-3 yr^-1")
    for qv in (0.1, 0.5, 0.99):
        xs = np.linspace(-0.9899, 0.9899, 4001)
        print(f"  pi_chi_eff_iso norm (q={qv}, a_max=0.99) = {float(np.trapezoid(pi_chi_eff_iso(xs, qv, 0.99), xs)):.6f}")
