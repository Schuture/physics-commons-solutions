#!/usr/bin/env python3
"""
Part II of PC-004785 (Revised — Multi-Start Converged Fits, Refitted Ablations,
and Full All-Parameter Profile-Deviance Scans):

Smooth Importance-Weighted Monte Carlo Forward-Modeling Population Synthesis
& 5-Model + Refitted Observational Ablation Study on all high-latitude Fermi-LAT
4LAC-DR3 AGNs (755 FSRQs + 1,379 BL Lacs, both z-known and z-missing; verified
against brute-force unweighted MC and independent 2x10^6 MC draws).

Models compared (all optimized to convergence via multi-start Powell + Nelder-Mead
+ Powell in normalized box coordinates on independent optimization draws):
  M0      : Single-population Giommi-like selection-only (skewed nu', beta_nuL=0, beta_CDL=0, SSC-like)
  M1      : Two-population FSRQ/BLL dichotomy with ZERO intra-class intrinsic slopes (beta_nuL=beta_CDL=beta_CDnu=kappa_G=0)
  M2      : Two-population dichotomy + free intra-class jet-frame slopes (blob p_s=4, EC Delta_p=2)
  M3      : Positive intrinsic sequence constrained (beta_nuL >= +0.30 in both classes; Fan+17 / Ou+26 literal test)
  M2_cont : Continuous-jet beaming sensitivity refit of M2 (p_s=3, EC p=5)

Refitted observational ablations of M2 (all remaining free parameters refitted to convergence):
  M2_noFermiGrad_refit : flat Fermi energy-flux limit (fermi_grad = 0), refitting FSRQ & BLL
  M2_noMissingZ_refit  : 100% BL Lac redshift completeness, refitting active BLL parameters
  M2_noECboost_refit   : disable EC differential beaming in FSRQs (Delta_p_EC = 0), refitting FSRQ
  M2_noBeaming_refit   : fix delta = Gamma = 10**logG_mu (zero beaming spread), refitting FSRQ & BLL
(Fixed-parameter perturbations M2_*_fixed are also recorded for diagnostic comparison.)

Verification, Convergence & Full All-Parameter Profiles:
  - 5-level MC convergence ladder: N_sim = 1e5, 2.5e5, 5e5, 1e6, 2e6
  - Independent 2e6 draw cross-check for every model, refitted ablation, and profile point
  - Brute-force unweighted rejection-sampling cross-check (N_raw = 5e6)
  - Full all-parameter profile-deviance scans for beta_nuL in BLL (refitting all 12 other
    parameters including redshift-completeness terms z_c0, z_cf and including G_z in the
    objective) and FSRQ (refitting all 10 other parameters), for both p_s=4 and p_s=3
  - End-to-end MOJAVE+OVRO closure test
"""
import gc as _gc, json, os, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from scipy import stats, optimize, special

ROOT = os.path.dirname(os.path.abspath(__file__))
MPC_TO_CM = 3.085677581491367e24
C_KMS = 299792.458
LN10 = np.log(10.0)
INV_LN10 = 1.0 / LN10
INV_SQRT2 = 1.0 / np.sqrt(2.0)
LOG10_1P3 = np.log10(1.3)
LOG10_55 = np.log10(55.0)

def build_cosmo_grid(z_min=0.004, z_max=4.2, n_grid=2500, H0=70.0, Om=0.3, Ol=0.7):
    zg = np.linspace(0.0, z_max, n_grid + 1)
    Ez = np.sqrt(Om * (1.0 + zg)**3 + Ol)
    invE = 1.0 / Ez
    dc = np.zeros_like(zg)
    dc[1:] = (C_KMS / H0) * np.cumsum(0.5 * (invE[:-1] + invE[1:]) * np.diff(zg))
    dL_cm = (1.0 + zg) * dc * MPC_TO_CM
    dV_dz = (dc**2) / Ez  # Exact persistent-source comoving volume element dV_c/dz propto d_c^2 / E(z)
    m = zg >= z_min
    return zg[m], np.log10(4.0 * np.pi * dL_cm[m]**2), dV_dz[m]

Z_GRID, LOG_4PIDL2_GRID, DV_GRID = build_cosmo_grid()

def make_base_draws(n_sim, seed):
    """Pre-draw Common Random Numbers (CRN) with high-efficiency exact importance proposals."""
    rng = np.random.default_rng(seed)
    # 1. Log-uniform redshift on [0.005, 4.0]
    u_z = rng.random(n_sim)
    logz = -2.30103 + (0.60206 + 2.30103) * u_z
    z = 10.0**logz
    jac_z = z * np.log(10.0)
    log_4pidl2 = np.interp(z, Z_GRID, LOG_4PIDL2_GRID)
    dV = np.interp(z, Z_GRID, DV_GRID)
    log1pz = np.log10(1.0 + z)

    # 2. Broad Gaussian proposal for jet-frame log10(L'_syn) centered at 41.2, sigma=1.8 (truncated [36.0, 46.0])
    logL_u = np.clip(rng.normal(41.2, 1.8, n_sim), 36.0, 46.0)
    q_L = np.exp(-0.5 * ((logL_u - 41.2) / 1.8)**2) / (1.8 * np.sqrt(2.0 * np.pi))
    inv_qL = 1.0 / np.maximum(q_L, 1e-12)

    # 3. Three-zone isotropic viewing angle proposal on [0, 40 deg]:
    #    55% in [0, 6 deg], 30% in [6, 15 deg], 15% in [15, 40 deg]
    c0 = 1.0
    c1 = np.cos(np.deg2rad(6.0))
    c2 = np.cos(np.deg2rad(15.0))
    c3 = np.cos(np.deg2rad(40.0))
    dc1, dc2, dc3 = c0 - c1, c1 - c2, c2 - c3
    dc_tot = dc1 + dc2 + dc3
    u_sel = rng.random(n_sim)
    u_th = rng.random(n_sim)
    z1 = u_sel < 0.55
    z2 = (u_sel >= 0.55) & (u_sel < 0.85)
    cos_th = np.where(z1, c1 + dc1 * u_th, np.where(z2, c2 + dc2 * u_th, c3 + dc3 * u_th))
    w_th = np.where(z1, (dc1 / 0.55) / dc_tot, np.where(z2, (dc2 / 0.30) / dc_tot, (dc3 / 0.15) / dc_tot))

    return dict(
        n=n_sim, z=z, jac_z=jac_z, dV=dV, log_4pidl2=log_4pidl2, log1pz=log1pz,
        logL_u=logL_u, inv_qL=inv_qL, cos_th=cos_th, w_th=w_th,
        e_G=rng.normal(0.0, 1.0, n_sim),
        e_nu0=rng.normal(0.0, 1.0, n_sim),
        e_nu1=rng.normal(0.0, 1.0, n_sim),
        e_cd=rng.normal(0.0, 1.0, n_sim),
        e_var=rng.normal(0.0, 1.0, n_sim),
        e_gam=rng.normal(0.0, 1.0, n_sim),
        e_bol=rng.normal(0.0, 1.0, n_sim),
        e_host=rng.normal(0.0, 1.0, n_sim),
    )

def augment_base(base):
    """Precompute exact parameter-independent terms to accelerate repeated objective calls."""
    b = dict(base)
    b['w_base'] = b['jac_z'] * b['dV'] * b['inv_qL'] * b['w_th']
    b['ln1pz'] = np.log1p(b['z'])
    b['exp_g1_logL'] = np.exp(0.3 * LN10 * b['logL_u'])
    b['dv_var'] = 0.20 * b['e_var']
    b['gam_f_noise'] = 0.194 * b['e_gam']
    b['gam_b_noise'] = 0.162 * b['e_gam']
    b['bol_f_noise'] = 0.150 * b['e_bol']
    b['bol_b_const'] = 0.676 + 0.146 * b['e_bol']
    b['log_Lhost'] = 44.15 + 0.25 * b['e_host']
    b['Lhost_lin'] = 10.0**np.clip(b['log_Lhost'], 40.0, 48.0)
    b['log_nu_opt_rest'] = 14.66 + b['log1pz']
    # Precompute fixed-Gamma Doppler factors for M0 (1.05, 0.25), M1_fsrq (1.18, 0.20), BLL (0.90, 0.28)
    for tag, mu, sig in [('bll', 0.90, 0.28), ('m0', 1.05, 0.25), ('fsrq0', 1.18, 0.20)]:
        logG = np.clip(mu + sig * b['e_G'], LOG10_1P3, LOG10_55)
        G = np.exp(LN10 * logG)
        delta = 1.0 / (G * (1.0 - np.sqrt(1.0 - 1.0 / (G * G)) * b['cos_th']))
        b[f'log_d_{tag}'] = np.log10(delta)
        b[f'log_G_{tag}'] = logG
    return b

def forward_class_weighted(base, is_fsrq, p, p_s=4.0, ec_mode=True,
                           fermi_grad=0.376, fermi_f0=-11.95, fermi_sig=0.16,
                           apply_missing_z=True, fix_beaming=False, sigma_var=0.20):
    """Evaluate exact smooth importance-weighted forward population for one class."""
    z = base['z']
    logL_p = base['logL_u']

    w_z = base['jac_z'] * base['dV'] * ((1.0 + z)**p['k_evol']) * np.exp(-z / max(p['z0'], 0.08))

    # Smooth broken power-law jet-frame LF dN/d(logL') weighted by 1/q_L
    dx = logL_p - p['l_brk']
    t1 = np.clip(p['g1'] * dx * LN10, -50.0, 50.0)
    t2 = np.clip(p['g2'] * dx * LN10, -50.0, 50.0)
    w_L = (1.0 / (np.exp(t1) + np.exp(t2))) * base['inv_qL']

    # Jet-frame synchrotron peak frequency
    if abs(p.get('nu_skew', 0.0)) > 1e-4:
        a_sk = p['nu_skew']
        d_sk = a_sk / np.sqrt(1.0 + a_sk**2)
        eps_nu = p['sig_nu'] * (d_sk * np.abs(base['e_nu0']) + np.sqrt(1.0 - d_sk**2) * base['e_nu1'])
    else:
        eps_nu = p['sig_nu'] * base['e_nu0']
    log_nu_p = p['mu_nu'] + p['beta_nuL'] * dx + eps_nu

    # Log-normal bulk Lorentz factor calibrated to Homan+2021 MOJAVE XIX
    logG_raw = p['logG_mu'] + p['logG_sig'] * base['e_G'] + p.get('kappa_G', 0.0) * dx
    Gamma = np.clip(10.0**logG_raw, 1.3, 55.0)

    if fix_beaming:
        delta = np.full(base['n'], 10.0**p['logG_mu'])
        Gamma = delta.copy()
    else:
        beta_v = np.sqrt(1.0 - 1.0 / (Gamma**2))
        delta = 1.0 / (Gamma * (1.0 - beta_v * base['cos_th']))
    log_d = np.log10(delta)
    log_G = np.log10(Gamma)

    # Jet-frame Compton dominance
    log_CD_int = (p['mu_cd']
                  + p['beta_CDL'] * dx
                  + p.get('beta_CDnu', 0.0) * (log_nu_p - p['mu_nu'])
                  + p['sig_cd'] * base['e_cd'])

    log_nu_rest = log_nu_p + log_d
    log_nu_obs = log_nu_rest - base['log1pz']
    dv_var = sigma_var * base['e_var'] if sigma_var > 0 else 0.0
    log_Lsyn = logL_p + p_s * log_d + dv_var

    if is_fsrq and ec_mode:
        # Exact Dermer (1995) comoving-to-observer EC transformation
        log_CD_obs = log_CD_int + 2.0 * (log_d - log_G)
    else:
        log_CD_obs = log_CD_int

    log_Lic = log_Lsyn + log_CD_obs

    # Empirical 4LAC-DR3 photon index & bolometric-to-band ratio
    if is_fsrq:
        gam_ph = np.clip(2.924 - 0.036 * log_nu_obs + 0.194 * base['e_gam'], 1.5, 3.1)
        bol_corr = 2.475 - 0.833 * gam_ph + 0.150 * base['e_bol']
    else:
        gam_ph = np.clip(3.504 - 0.100 * log_nu_obs + 0.162 * base['e_gam'], 1.3, 2.9)
        bol_corr = 0.676 + 0.146 * base['e_bol']

    log_nuFnu_syn = log_Lsyn - base['log_4pidl2']
    log_nuFnu_ic = log_Lic - base['log_4pidl2']
    log_Fgamma = log_nuFnu_ic + bol_corr
    log_Lgamma = log_Fgamma + base['log_4pidl2'] + (gam_ph - 2.0) * base['log1pz']

    # Empirical Fermi-LAT 4LAC-DR3 soft detection probability
    f_lim = fermi_f0 + fermi_grad * (gam_ph - 2.2)
    p_det = 0.5 * (1.0 + special.erf((log_Fgamma - f_lim) / (np.sqrt(2.0) * fermi_sig)))

    w_det = w_z * w_L * base['w_th'] * p_det
    w_sum = np.sum(w_det)
    if w_sum <= 1e-30:
        return None
    w_det = w_det / w_sum

    # Host-galaxy optical dilution redshift completeness for BL Lacs
    if is_fsrq or (not apply_missing_z):
        p_z = np.ones(base['n'])
    else:
        log_Lhost = 44.15 + 0.25 * base['e_host']
        log_nu_opt_rest = 14.66 + base['log1pz']
        log_Lopt_jet = log_Lsyn - 0.14 * (log_nu_rest - log_nu_opt_rest)**2
        log_contrast = log_Lhost - log_Lopt_jet
        log_Fopt_tot = np.log10(10.0**np.clip(log_Lhost, 40, 48) + 10.0**np.clip(log_Lopt_jet, 35, 50)) - base['log_4pidl2']
        score = (log_contrast - p.get('z_c0', -0.70)) / p.get('z_sig', 1.00) + p.get('z_cf', 0.90) * (log_Fopt_tot + 12.2)
        p_z = 0.5 * (1.0 + special.erf(score / np.sqrt(2.0)))

    w_hasz = w_det * p_z
    n_eff = float(1.0 / np.sum(w_det**2))

    return dict(
        is_fsrq=np.full(base['n'], is_fsrq, dtype=bool),
        z=z, logL_p=logL_p, log_nu_p=log_nu_p, log_CD_int=log_CD_int,
        log_d=log_d, log_G=log_G,
        log_nu_rest=log_nu_rest, log_nu_obs=log_nu_obs,
        log_Lsyn=log_Lsyn, log_Lic=log_Lic, log_Lgamma=log_Lgamma,
        log_CD_obs=log_CD_obs, log_nuFnu_syn=log_nuFnu_syn,
        log_Fgamma=log_Fgamma, gam_ph=gam_ph,
        w_det=w_det, w_hasz=w_hasz, p_z=p_z, n_eff=n_eff
    )

def combine_weighted(sf, sb, frac_f):
    out = {}
    for k in sf:
        if k == 'n_eff': continue
        if k in ('w_det', 'w_hasz'):
            out[k] = np.concatenate([frac_f * sf[k], (1.0 - frac_f) * sb[k]])
        else:
            out[k] = np.concatenate([sf[k], sb[k]])
    out['n_eff'] = float((np.sum(out['w_det'])**2) / np.sum(out['w_det']**2))
    out['n_eff_f'] = sf['n_eff']
    out['n_eff_b'] = sb['n_eff']
    return out

def w_linregress(x, y, w):
    ws = np.sum(w)
    if ws <= 0: return None, None
    wn = w / ws
    mx, my = np.sum(wn * x), np.sum(wn * y)
    dx, dy = x - mx, y - my
    vx, vy, cxy = np.sum(wn * dx * dx), np.sum(wn * dy * dy), np.sum(wn * dx * dy)
    if vx <= 1e-12 or vy <= 1e-12: return None, None
    return float(cxy / vx), float(cxy / np.sqrt(vx * vy))

def deviance_2d_weighted(H_obs, x_sim, y_sim, w_sim, xedges, yedges):
    H_sim, _, _ = np.histogram2d(x_sim, y_sim, bins=[xedges, yedges], weights=w_sim)
    s_sim = H_sim.sum()
    if s_sim <= 0: return 1e6
    eps = 1e-4 / H_sim.size
    q = (H_sim / s_sim + eps) / (1.0 + eps * H_sim.size)
    p = H_obs / H_obs.sum()
    nz = H_obs > 0
    return float(2.0 * np.sum(H_obs[nz] * np.log(p[nz] / q[nz])))

def fast_deviance_2d(H_obs, x_sim, y_sim, w_sim, xedges, yedges):
    """Exact bincount equivalent of deviance_2d_weighted for uniformly spaced edges."""
    nx = len(xedges) - 1
    ny = len(yedges) - 1
    x0, x1 = xedges[0], xedges[-1]
    y0, y1 = yedges[0], yedges[-1]
    ix = np.floor((x_sim - x0) * (nx / (x1 - x0))).astype(np.int64)
    iy = np.floor((y_sim - y0) * (ny / (y1 - y0))).astype(np.int64)
    ix = np.where(x_sim == x1, nx - 1, ix)
    iy = np.where(y_sim == y1, ny - 1, iy)
    m = (ix >= 0) & (ix < nx) & (iy >= 0) & (iy < ny)
    H_sim = np.bincount(ix[m] * ny + iy[m], weights=w_sim[m], minlength=nx * ny).reshape(nx, ny)
    s_sim = H_sim.sum()
    if s_sim <= 0: return 1e6
    eps = 1e-4 / H_sim.size
    q = (H_sim / s_sim + eps) / (1.0 + eps * H_sim.size)
    p = H_obs / H_obs.sum()
    nz = H_obs > 0
    return float(2.0 * np.sum(H_obs[nz] * np.log(p[nz] / q[nz])))

def _bin1d(x, x0, x1, inv_dx, nx):
    ix = np.floor((x - x0) * inv_dx).astype(np.int32)
    ix[x == x1] = nx - 1
    return ix

def _dev_from_ix(ix, y, w, m):
    nx, ny, nbin, x0, x1, inv_dx, y0, y1, inv_dy, nz, h_nz, log_p_nz, eps, norm_q = m
    iy = np.floor((y - y0) * inv_dy).astype(np.int32)
    iy[y == y1] = ny - 1
    idx = ix * ny + iy
    idx[(ix < 0) | (ix >= nx) | (iy < 0) | (iy >= ny)] = nbin
    H_sim = np.bincount(idx, weights=w, minlength=nbin + 1)[:nbin]
    s_sim = H_sim.sum()
    if s_sim <= 0: return 1e6
    q_nz = (H_sim[nz] / s_sim + eps) / norm_q
    return float(2.0 * np.sum(h_nz * (log_p_nz - np.log(q_nz))))

def fast_eval_fsrq_obj(base, T, p, p_s=4.0, ec_mode=True, fermi_grad=0.376,
                       fermi_f0=-11.95, fermi_sig=0.16, fix_beaming=False):
    dx = base['logL_u'] - p['l_brk']
    w_z_L = base['w_base'] * np.exp(p['k_evol'] * base['ln1pz'] - base['z'] / max(p['z0'], 0.08))
    t1_exp = base['exp_g1_logL'] * np.exp(-0.3 * LN10 * p['l_brk'])
    t2 = np.clip(p['g2'] * LN10 * dx, -50.0, 50.0)
    w_z_L /= (t1_exp + np.exp(t2))

    log_nu_p = p['mu_nu'] + p['beta_nuL'] * dx + p['sig_nu'] * base['e_nu0']
    if fix_beaming:
        log_d = p['logG_mu']
        log_G = p['logG_mu']
    elif abs(p.get('kappa_G', 0.0)) < 1e-12:
        log_d = base['log_d_fsrq0']
        log_G = base['log_G_fsrq0']
    else:
        log_G = np.clip(p['logG_mu'] + p['logG_sig'] * base['e_G'] + p['kappa_G'] * dx, LOG10_1P3, LOG10_55)
        Gamma = np.exp(LN10 * log_G)
        delta = 1.0 / (Gamma * (1.0 - np.sqrt(1.0 - 1.0 / (Gamma * Gamma)) * base['cos_th']))
        log_d = np.log(delta) * INV_LN10

    log_CD_int = p['mu_cd'] + p['beta_CDL'] * dx + p['sig_cd'] * base['e_cd']
    log_nu_rest = log_nu_p + log_d
    log_nu_obs = log_nu_rest - base['log1pz']
    log_Lsyn = base['logL_u'] + p_s * log_d + base['dv_var']
    log_CD_obs = log_CD_int + 2.0 * (log_d - log_G) if ec_mode else log_CD_int

    gam_ph = np.clip(2.924 - 0.036 * log_nu_obs + base['gam_f_noise'], 1.5, 3.1)
    log_Fgamma = (log_Lsyn + log_CD_obs) - base['log_4pidl2'] + (2.475 - 0.833 * gam_ph + base['bol_f_noise'])
    log_Lgamma = log_Fgamma + base['log_4pidl2'] + (gam_ph - 2.0) * base['log1pz']
    f_lim = fermi_f0 + fermi_grad * (gam_ph - 2.2)
    p_det = 0.5 * (1.0 + special.erf((log_Fgamma - f_lim) * (INV_SQRT2 / fermi_sig)))
    w_det = w_z_L * p_det
    w_sum = float(np.sum(w_det))
    if w_sum <= 1e-30: return 1e9
    w_det /= w_sum
    if 1.0 / float(np.dot(w_det, w_det)) < 500.0: return 1e9
    m_fs = T['meta']['fsrq_nu_Lsyn']
    m_fg = T['meta']['fsrq_nu_Lgam']
    m_fc = T['meta']['fsrq_nuobs_CD']
    ix_r = _bin1d(log_nu_rest, m_fs[3], m_fs[4], m_fs[5], m_fs[0])
    ix_o = _bin1d(log_nu_obs, m_fc[3], m_fc[4], m_fc[5], m_fc[0])
    return (_dev_from_ix(ix_r, log_Lsyn, w_det, m_fs) +
            _dev_from_ix(ix_r, log_Lgamma, w_det, m_fg) +
            _dev_from_ix(ix_o, log_CD_obs, w_det, m_fc))

def fast_eval_bll_obj(base, T, p, p_s=4.0, fermi_grad=0.376, fermi_f0=-11.95,
                      fermi_sig=0.16, apply_missing_z=True, fix_beaming=False, gz_w=2.0):
    dx = base['logL_u'] - p['l_brk']
    w_z_L = base['w_base'] * np.exp(p['k_evol'] * base['ln1pz'] - base['z'] / max(p['z0'], 0.08))
    t1_exp = base['exp_g1_logL'] * np.exp(-0.3 * LN10 * p['l_brk'])
    t2 = np.clip(p['g2'] * LN10 * dx, -50.0, 50.0)
    w_z_L /= (t1_exp + np.exp(t2))

    log_nu_p = p['mu_nu'] + p['beta_nuL'] * dx + p['sig_nu'] * base['e_nu0']
    log_d = p['logG_mu'] if fix_beaming else base['log_d_bll']
    log_CD_obs = p['mu_cd'] + p['beta_CDL'] * dx + p.get('beta_CDnu', 0.0) * (log_nu_p - p['mu_nu']) + p['sig_cd'] * base['e_cd']
    log_nu_rest = log_nu_p + log_d
    log_nu_obs = log_nu_rest - base['log1pz']
    log_Lsyn = base['logL_u'] + p_s * log_d + base['dv_var']

    gam_ph = np.clip(3.504 - 0.100 * log_nu_obs + base['gam_b_noise'], 1.3, 2.9)
    log_Fgamma = (log_Lsyn + log_CD_obs) - base['log_4pidl2'] + base['bol_b_const']
    log_Lgamma = log_Fgamma + base['log_4pidl2'] + (gam_ph - 2.0) * base['log1pz']
    f_lim = fermi_f0 + fermi_grad * (gam_ph - 2.2)
    p_det = 0.5 * (1.0 + special.erf((log_Fgamma - f_lim) * (INV_SQRT2 / fermi_sig)))
    w_det = w_z_L * p_det
    w_sum = float(np.sum(w_det))
    if w_sum <= 1e-30: return 1e9, 1e9, 1e9
    w_det /= w_sum
    if 1.0 / float(np.dot(w_det, w_det)) < 500.0: return 1e9, 1e9, 1e9

    if apply_missing_z:
        log_Lopt_jet = log_Lsyn - 0.14 * (log_nu_rest - base['log_nu_opt_rest'])**2
        log_contrast = base['log_Lhost'] - log_Lopt_jet
        log_Fopt_tot = np.log(base['Lhost_lin'] + np.exp(LN10 * np.clip(log_Lopt_jet, 35.0, 50.0))) * INV_LN10 - base['log_4pidl2']
        score = (log_contrast - p.get('z_c0', -0.70)) / p.get('z_sig', 1.00) + p.get('z_cf', 0.90) * (log_Fopt_tot + 12.2)
        p_z = 0.5 * (1.0 + special.erf(score * INV_SQRT2))
        w_hasz = w_det * p_z
    else:
        w_hasz = w_det

    m_bs = T['meta']['bll_nu_Lsyn']
    m_bg = T['meta']['bll_nu_Lgam']
    m_bc = T['meta']['bll_nuobs_CD']
    ix_r = _bin1d(log_nu_rest, m_bs[3], m_bs[4], m_bs[5], m_bs[0])
    ix_o = _bin1d(log_nu_obs, m_bc[3], m_bc[4], m_bc[5], m_bc[0])
    G1 = _dev_from_ix(ix_r, log_Lsyn, w_hasz, m_bs)
    G2 = _dev_from_ix(ix_r, log_Lgamma, w_hasz, m_bg)
    G3 = _dev_from_ix(ix_o, log_CD_obs, w_det, m_bc)

    G_z = 0.0
    if apply_missing_z:
        zbins = T['bll_zbins']
        zb = np.searchsorted(zbins, log_nu_obs, side='right') - 1
        zb[(zb < 0) | (zb >= 5)] = 5
        wd_b = np.bincount(zb, weights=w_det, minlength=6)[:5]
        wz_b = np.bincount(zb, weights=w_hasz, minlength=6)[:5]
        q = np.clip(wz_b / np.maximum(wd_b, 1e-12), 1e-4, 1.0 - 1e-4)
        k = T['bll_hz_k']; n = T['bll_hz_n']
        pe = np.clip(k / n, 1e-4, 1.0 - 1e-4)
        G_z = float(2.0 * np.sum(k * np.log(pe / q) + (n - k) * np.log((1.0 - pe) / (1.0 - q))))
    return G1 + G2 + G3 + gz_w * G_z, G1 + G2 + G3, G_z

def fast_eval_m0_obj(base, T, p):
    dx = base['logL_u'] - p['l_brk']
    w_z_L = base['w_base'] * np.exp(p['k_evol'] * base['ln1pz'] - base['z'] / max(p['z0'], 0.08))
    t1_exp = base['exp_g1_logL'] * np.exp(-0.3 * LN10 * p['l_brk'])
    t2 = np.clip(p['g2'] * LN10 * dx, -50.0, 50.0)
    w_z_L /= (t1_exp + np.exp(t2))
    a_sk = p['nu_skew']
    if abs(a_sk) > 1e-4:
        d_sk = a_sk / np.sqrt(1.0 + a_sk * a_sk)
        eps_nu = p['sig_nu'] * (d_sk * np.abs(base['e_nu0']) + np.sqrt(1.0 - d_sk * d_sk) * base['e_nu1'])
    else:
        eps_nu = p['sig_nu'] * base['e_nu0']
    log_nu_p = p['mu_nu'] + eps_nu
    log_d = base['log_d_m0']
    log_CD_obs = p['mu_cd'] + p['sig_cd'] * base['e_cd']
    log_nu_rest = log_nu_p + log_d
    log_nu_obs = log_nu_rest - base['log1pz']
    log_Lsyn = base['logL_u'] + 4.0 * log_d + base['dv_var']
    gam_ph = np.clip(3.504 - 0.100 * log_nu_obs + base['gam_b_noise'], 1.3, 2.9)
    log_Fgamma = (log_Lsyn + log_CD_obs) - base['log_4pidl2'] + base['bol_b_const']
    log_Lgamma = log_Fgamma + base['log_4pidl2'] + (gam_ph - 2.0) * base['log1pz']
    f_lim = -11.95 + 0.376 * (gam_ph - 2.2)
    p_det = 0.5 * (1.0 + special.erf((log_Fgamma - f_lim) * (INV_SQRT2 / 0.16)))
    w_det = w_z_L * p_det
    w_sum = float(np.sum(w_det))
    if w_sum <= 1e-30: return 1e9
    w_det /= w_sum
    if 1.0 / float(np.dot(w_det, w_det)) < 500.0: return 1e9
    log_Lopt_jet = log_Lsyn - 0.14 * (log_nu_rest - base['log_nu_opt_rest'])**2
    log_contrast = base['log_Lhost'] - log_Lopt_jet
    log_Fopt_tot = np.log(base['Lhost_lin'] + np.exp(LN10 * np.clip(log_Lopt_jet, 35.0, 50.0))) * INV_LN10 - base['log_4pidl2']
    score = (log_contrast - p['z_c0']) / 1.0 + 0.6 * (log_Fopt_tot + 12.2)
    w_hasz = w_det * (0.5 * (1.0 + special.erf(score * INV_SQRT2)))
    m1 = T['meta']['all_nu_Lsyn']; m2 = T['meta']['all_nu_Lgam']
    m3 = T['meta']['all_nuobs_CD']; m4 = T['meta']['all_nuobs_Gam']
    ix_r = _bin1d(log_nu_rest, m1[3], m1[4], m1[5], m1[0])
    ix_o = _bin1d(log_nu_obs, m3[3], m3[4], m3[5], m3[0])
    return (_dev_from_ix(ix_r, log_Lsyn, w_hasz, m1) +
            _dev_from_ix(ix_r, log_Lgamma, w_hasz, m2) +
            _dev_from_ix(ix_o, log_CD_obs, w_det, m3) +
            _dev_from_ix(ix_o, gam_ph, w_det, m4))

def sliced_w1_weighted(x_obs, y_obs, x_sim, y_sim, w_sim):
    sx, sy = np.std(x_obs), np.std(y_obs)
    mx, my = np.mean(x_obs), np.mean(y_obs)
    xo, yo = (x_obs - mx) / sx, (y_obs - my) / sy
    keep = w_sim > (1e-6 * np.max(w_sim))
    xs, ys, ws = (x_sim[keep] - mx) / sx, (y_sim[keep] - my) / sy, w_sim[keep]
    cdf = np.cumsum(ws); cdf /= cdf[-1]
    idx = np.searchsorted(cdf, (np.arange(15000) + 0.5) / 15000.0)
    xs, ys = xs[idx], ys[idx]
    return float(np.mean([stats.wasserstein_distance(np.cos(a)*xo + np.sin(a)*yo, np.cos(a)*xs + np.sin(a)*ys)
                          for a in np.linspace(0.0, np.pi, 16, endpoint=False)]))

def build_targets(df):
    blz = df[df['cls'].isin(['fsrq', 'bll'])].copy()
    fsrq = blz[blz['cls'] == 'fsrq']
    bll = blz[blz['cls'] == 'bll']
    def clean2(s, c1, c2):
        m = np.isfinite(s[c1]) & np.isfinite(s[c2])
        return s[c1].values[m], s[c2].values[m]
    edges = {
        'all_nu_Lsyn': (np.linspace(11.5, 18.5, 15), np.linspace(42.5, 48.0, 12)),
        'all_nu_Lgam': (np.linspace(11.5, 18.5, 15), np.linspace(42.5, 49.0, 14)),
        'all_nuobs_CD': (np.linspace(11.5, 18.5, 15), np.linspace(-1.4, 1.8, 13)),
        'all_nuobs_Gam': (np.linspace(11.5, 18.5, 15), np.linspace(1.4, 2.9, 11)),
        'fsrq_nu_Lsyn': (np.linspace(11.8, 15.2, 9), np.linspace(44.0, 48.0, 9)),
        'fsrq_nu_Lgam': (np.linspace(11.8, 15.2, 9), np.linspace(44.5, 49.0, 10)),
        'fsrq_nuobs_CD': (np.linspace(11.5, 15.0, 9), np.linspace(-0.8, 1.8, 10)),
        'bll_nu_Lsyn': (np.linspace(12.0, 18.5, 11), np.linspace(42.5, 47.0, 10)),
        'bll_nu_Lgam': (np.linspace(12.0, 18.5, 11), np.linspace(42.5, 47.5, 11)),
        'bll_nuobs_CD': (np.linspace(12.0, 18.5, 11), np.linspace(-1.4, 0.8, 10)),
    }
    raw = {
        'all_nu_Lsyn': clean2(blz, 'log_nu_syn_rest', 'log_Lsyn_peak'),
        'all_nu_Lgam': clean2(blz, 'log_nu_syn_rest', 'log_Lgamma'),
        'all_nuobs_CD': clean2(blz, 'log_nu_syn_obs', 'log_CD_obs'),
        'all_nuobs_Gam': clean2(blz, 'log_nu_syn_obs', 'PL_Index'),
        'fsrq_nu_Lsyn': clean2(fsrq, 'log_nu_syn_rest', 'log_Lsyn_peak'),
        'fsrq_nu_Lgam': clean2(fsrq, 'log_nu_syn_rest', 'log_Lgamma'),
        'fsrq_nuobs_CD': clean2(fsrq, 'log_nu_syn_obs', 'log_CD_obs'),
        'bll_nu_Lsyn': clean2(bll, 'log_nu_syn_rest', 'log_Lsyn_peak'),
        'bll_nu_Lgam': clean2(bll, 'log_nu_syn_rest', 'log_Lgamma'),
        'bll_nuobs_CD': clean2(bll, 'log_nu_syn_obs', 'log_CD_obs'),
    }
    hists = {k: np.histogram2d(raw[k][0], raw[k][1], bins=edges[k])[0] for k in raw}
    meta = {}
    for k, H in hists.items():
        xe, ye = edges[k]
        nx, ny = len(xe) - 1, len(ye) - 1
        nbin = nx * ny
        p_h = (H / H.sum()).ravel()
        nz = np.flatnonzero(H.ravel() > 0)
        h_nz = H.ravel()[nz]
        log_p_nz = np.log(p_h[nz])
        eps = 1e-4 / nbin
        norm_q = 1.0 + eps * nbin
        meta[k] = (nx, ny, nbin, float(xe[0]), float(xe[-1]), float(nx / (xe[-1] - xe[0])),
                   float(ye[0]), float(ye[-1]), float(ny / (ye[-1] - ye[0])),
                   nz, h_nz, log_p_nz, eps, norm_q)
    zbins = np.array([11.0, 13.5, 14.5, 15.5, 16.5, 20.5])
    mb = np.isfinite(bll['log_nu_syn_obs'])
    nu_b = bll['log_nu_syn_obs'].values[mb]
    hz_b = np.isfinite(bll['Redshift'].values[mb])
    hz_n = np.array([int(((nu_b >= zbins[i]) & (nu_b < zbins[i+1])).sum()) for i in range(5)])
    hz_k = np.array([int(hz_b[(nu_b >= zbins[i]) & (nu_b < zbins[i+1])].sum()) for i in range(5)])
    return dict(raw=raw, edges=edges, hists=hists, meta=meta, fsrq_frac=len(fsrq)/(len(fsrq)+len(bll)),
                bll_zbins=zbins, bll_hz_n=hz_n, bll_hz_k=hz_k, bll_hz_frac=hz_k/hz_n)

def evaluate_weighted(sim, T, single_pop=False, do_w1=True):
    wd, wz = sim['w_det'], sim['w_hasz']
    G1 = deviance_2d_weighted(T['hists']['all_nu_Lsyn'], sim['log_nu_rest'], sim['log_Lsyn'], wz, *T['edges']['all_nu_Lsyn'])
    G2 = deviance_2d_weighted(T['hists']['all_nu_Lgam'], sim['log_nu_rest'], sim['log_Lgamma'], wz, *T['edges']['all_nu_Lgam'])
    G3 = deviance_2d_weighted(T['hists']['all_nuobs_CD'], sim['log_nu_obs'], sim['log_CD_obs'], wd, *T['edges']['all_nuobs_CD'])
    G4 = deviance_2d_weighted(T['hists']['all_nuobs_Gam'], sim['log_nu_obs'], sim['gam_ph'], wd, *T['edges']['all_nuobs_Gam'])
    G_all = G1 + G2 + G3 + G4
    W_all = float(np.mean([
        sliced_w1_weighted(*T['raw']['all_nu_Lsyn'], sim['log_nu_rest'], sim['log_Lsyn'], wz),
        sliced_w1_weighted(*T['raw']['all_nu_Lgam'], sim['log_nu_rest'], sim['log_Lgamma'], wz),
        sliced_w1_weighted(*T['raw']['all_nuobs_CD'], sim['log_nu_obs'], sim['log_CD_obs'], wd),
        sliced_w1_weighted(*T['raw']['all_nuobs_Gam'], sim['log_nu_obs'], sim['gam_ph'], wd),
    ])) if do_w1 else None

    slopes = {
        'all_Lsyn_nu': w_linregress(sim['log_nu_rest'], sim['log_Lsyn'], wz),
        'all_Lgam_nu': w_linregress(sim['log_nu_rest'], sim['log_Lgamma'], wz),
        'all_CD_nuobs': w_linregress(sim['log_nu_obs'], sim['log_CD_obs'], wd),
        'all_CD_Lsyn': w_linregress(sim['log_Lsyn'], sim['log_CD_obs'], wz),
        'all_CD_Lgam': w_linregress(sim['log_Lgamma'], sim['log_CD_obs'], wz),
    }

    G_cls, G_cls_2D, G_fsrq, G_bll_2D, G_bll_obj, G_z, W_cls, G_parts = None, None, None, None, None, 0.0, None, {}
    if not single_pop:
        mf = sim['is_fsrq']; mb = ~mf
        G_fs = deviance_2d_weighted(T['hists']['fsrq_nu_Lsyn'], sim['log_nu_rest'][mf], sim['log_Lsyn'][mf], wz[mf], *T['edges']['fsrq_nu_Lsyn'])
        G_fg = deviance_2d_weighted(T['hists']['fsrq_nu_Lgam'], sim['log_nu_rest'][mf], sim['log_Lgamma'][mf], wz[mf], *T['edges']['fsrq_nu_Lgam'])
        G_fc = deviance_2d_weighted(T['hists']['fsrq_nuobs_CD'], sim['log_nu_obs'][mf], sim['log_CD_obs'][mf], wd[mf], *T['edges']['fsrq_nuobs_CD'])
        G_bs = deviance_2d_weighted(T['hists']['bll_nu_Lsyn'], sim['log_nu_rest'][mb], sim['log_Lsyn'][mb], wz[mb], *T['edges']['bll_nu_Lsyn'])
        G_bg = deviance_2d_weighted(T['hists']['bll_nu_Lgam'], sim['log_nu_rest'][mb], sim['log_Lgamma'][mb], wz[mb], *T['edges']['bll_nu_Lgam'])
        G_bc = deviance_2d_weighted(T['hists']['bll_nuobs_CD'], sim['log_nu_obs'][mb], sim['log_CD_obs'][mb], wd[mb], *T['edges']['bll_nuobs_CD'])
        zbins = T['bll_zbins']; nu_b = sim['log_nu_obs'][mb]; wd_b, wz_b = wd[mb], wz[mb]
        sim_hz = []
        for i in range(5):
            inb = (nu_b >= zbins[i]) & (nu_b < zbins[i+1])
            q = float(np.clip(np.sum(wz_b[inb]) / max(np.sum(wd_b[inb]), 1e-12), 1e-4, 1.0 - 1e-4))
            sim_hz.append(q)
            k, n = T['bll_hz_k'][i], T['bll_hz_n'][i]
            pe = np.clip(k / n, 1e-4, 1.0 - 1e-4)
            G_z += 2.0 * (k * np.log(pe / q) + (n - k) * np.log((1 - pe) / (1 - q)))
        G_fsrq = float(G_fs + G_fg + G_fc)
        G_bll_2D = float(G_bs + G_bg + G_bc)
        G_bll_obj = float(G_bll_2D + 2.0 * G_z)
        G_cls_2D = float(G_fsrq + G_bll_2D)
        G_cls = float(G_cls_2D + G_z)
        G_parts = dict(G_fs=G_fs, G_fg=G_fg, G_fc=G_fc, G_bs=G_bs, G_bg=G_bg, G_bc=G_bc, G_z=G_z)
        if do_w1:
            W_cls = float(np.mean([
                sliced_w1_weighted(*T['raw']['fsrq_nu_Lsyn'], sim['log_nu_rest'][mf], sim['log_Lsyn'][mf], wz[mf]),
                sliced_w1_weighted(*T['raw']['fsrq_nu_Lgam'], sim['log_nu_rest'][mf], sim['log_Lgamma'][mf], wz[mf]),
                sliced_w1_weighted(*T['raw']['fsrq_nuobs_CD'], sim['log_nu_obs'][mf], sim['log_CD_obs'][mf], wd[mf]),
                sliced_w1_weighted(*T['raw']['bll_nu_Lsyn'], sim['log_nu_rest'][mb], sim['log_Lsyn'][mb], wz[mb]),
                sliced_w1_weighted(*T['raw']['bll_nu_Lgam'], sim['log_nu_rest'][mb], sim['log_Lgamma'][mb], wz[mb]),
                sliced_w1_weighted(*T['raw']['bll_nuobs_CD'], sim['log_nu_obs'][mb], sim['log_CD_obs'][mb], wd[mb]),
            ]))
        slopes['fsrq_Lsyn_nu'] = w_linregress(sim['log_nu_rest'][mf], sim['log_Lsyn'][mf], wz[mf])
        slopes['fsrq_Lgam_nu'] = w_linregress(sim['log_nu_rest'][mf], sim['log_Lgamma'][mf], wz[mf])
        slopes['fsrq_CD_nuobs'] = w_linregress(sim['log_nu_obs'][mf], sim['log_CD_obs'][mf], wd[mf])
        slopes['fsrq_CD_Lgam'] = w_linregress(sim['log_Lgamma'][mf], sim['log_CD_obs'][mf], wz[mf])
        slopes['bll_Lsyn_nu'] = w_linregress(sim['log_nu_rest'][mb], sim['log_Lsyn'][mb], wz[mb])
        slopes['bll_Lgam_nu'] = w_linregress(sim['log_nu_rest'][mb], sim['log_Lgamma'][mb], wz[mb])
        slopes['bll_CD_nuobs'] = w_linregress(sim['log_nu_obs'][mb], sim['log_CD_obs'][mb], wd[mb])
        slopes['bll_CD_nuobs_z'] = w_linregress(sim['log_nu_obs'][mb], sim['log_CD_obs'][mb], wz[mb])
        slopes['bll_CD_nuobs_noz'] = w_linregress(sim['log_nu_obs'][mb], sim['log_CD_obs'][mb], np.maximum(wd[mb] - wz[mb], 0.0))
        slopes['bll_CD_Lgam'] = w_linregress(sim['log_Lgamma'][mb], sim['log_CD_obs'][mb], wz[mb])
        slopes['bll_hz_overall'] = float(np.sum(wz_b) / np.sum(wd_b))
        slopes['bll_hz_bins'] = sim_hz
        wn_f = wz[mf] / np.sum(wz[mf])
        wn_b = wz[mb] / np.sum(wz[mb])
        slopes['fsrq_sig_logd'] = float(np.sqrt(np.sum(wn_f * (sim['log_d'][mf] - np.sum(wn_f * sim['log_d'][mf]))**2)))
        slopes['bll_sig_logd'] = float(np.sqrt(np.sum(wn_b * (sim['log_d'][mb] - np.sum(wn_b * sim['log_d'][mb]))**2)))

    return dict(n_eff=sim['n_eff'], n_eff_f=sim.get('n_eff_f'), n_eff_b=sim.get('n_eff_b'),
                G_all=float(G_all), G_Lsyn=G1, G_Lgam=G2, G_CD=G3, G_Gam=G4,
                W_all=W_all, G_cls=G_cls, G_cls_2D=G_cls_2D,
                G_fsrq=G_fsrq, G_bll_2D=G_bll_2D, G_bll_obj=G_bll_obj,
                G_z=float(G_z), W_cls=W_cls, G_parts=G_parts, slopes=slopes)

# ---------------------------------------------------------------------------
# Generic 2-stage multi-start box-normalized optimizer (Powell + NM + Powell)
# ---------------------------------------------------------------------------
def multistart_optimize(obj_coarse, obj_fine, starts_x, bounds,
                        coarse_maxfev=500, n_polish=2,
                        fine_powell1=900, fine_nm=700, fine_powell2=700,
                        obj_val=None):
    lo = np.array([b[0] for b in bounds], dtype=float)
    hi = np.array([b[1] for b in bounds], dtype=float)
    dim = len(bounds)
    box = [(0.0, 1.0)] * dim

    def f_c(z):
        if np.any(z < 0.0) or np.any(z > 1.0): return 1e9
        return obj_coarse(lo + z * (hi - lo))

    def f_f(z):
        if np.any(z < 0.0) or np.any(z > 1.0): return 1e9
        return obj_fine(lo + z * (hi - lo))

    def f_v(z):
        if obj_val is None: return f_f(z)
        if np.any(z < 0.0) or np.any(z > 1.0): return 1e9
        return obj_val(lo + z * (hi - lo))

    cands = []
    for x0 in starts_x:
        z0 = np.clip((np.asarray(x0, dtype=float) - lo) / (hi - lo), 1e-4, 1.0 - 1e-4)
        r = optimize.minimize(f_c, z0, method='Powell', bounds=box,
                              options={'maxfev': coarse_maxfev, 'ftol': 5e-4, 'xtol': 5e-4})
        z_end = np.clip(r.x, 0.0, 1.0)
        val_fine = f_f(z_end)
        val_raw = f_f(z0)
        if val_raw < val_fine:
            cands.append((val_raw, float(r.fun), z0))
        cands.append((val_fine, float(r.fun), z_end))

    cands.sort(key=lambda t: t[0])

    # Choose up to n_polish distinct basins from Stage 1
    chosen = []
    for cand in cands:
        if len(chosen) >= n_polish:
            break
        if all(np.linalg.norm(cand[2] - ch[2]) > 0.08 for ch in chosen):
            chosen.append(cand)
    for cand in cands:
        if len(chosen) >= n_polish:
            break
        if all(cand is not ch for ch in chosen):
            chosen.append(cand)

    stage2_p1 = []
    checkpoints = []
    for ch in chosen:
        z_init = ch[2]
        r1 = optimize.minimize(f_f, z_init, method='Powell', bounds=box,
                               options={'maxfev': fine_powell1, 'ftol': 1e-4, 'xtol': 1e-4})
        z1 = np.clip(r1.x, 0.0, 1.0)
        v1_f = float(r1.fun)
        stage2_p1.append((v1_f, z1))
        checkpoints.append((f_v(z1), v1_f, z1, 'powell1'))

    stage2_p1.sort(key=lambda t: t[0])
    z1_best = stage2_p1[0][1]

    # Deep Nelder-Mead + Powell polish on the best Stage-2a basin
    simp = np.tile(z1_best, (dim + 1, 1))
    for j in range(dim):
        simp[j + 1, j] = np.clip(z1_best[j] + (0.04 if z1_best[j] < 0.92 else -0.04), 0.0, 1.0)
    r2 = optimize.minimize(f_f, z1_best, method='Nelder-Mead',
                           options={'initial_simplex': simp, 'maxfev': fine_nm,
                                    'xatol': 1e-3, 'fatol': 1e-2, 'adaptive': True})
    z2 = np.clip(r2.x, 0.0, 1.0)
    checkpoints.append((f_v(z2), float(r2.fun), z2, 'nm'))

    if fine_powell2 > 0:
        r3 = optimize.minimize(f_f, z2, method='Powell', bounds=box,
                               options={'maxfev': fine_powell2, 'ftol': 1e-4, 'xtol': 1e-4})
        z3 = np.clip(r3.x, 0.0, 1.0)
        checkpoints.append((f_v(z3), float(r3.fun), z3, 'powell2'))

    # Select best checkpoint on independent validation draw (prevents MC tail overfitting)
    checkpoints.sort(key=lambda t: t[0])
    best_val, best_fine, best_z, best_tag = checkpoints[0]
    best_x = lo + best_z * (hi - lo)
    diag = dict(
        stage1=[dict(coarse=float(c[1]), fine=float(c[0]),
                     x=(lo + c[2] * (hi - lo)).tolist()) for c in cands],
        stage2=[dict(tag=t[3], val=float(t[0]), fine=float(t[1])) for t in checkpoints],
        selected_tag=best_tag,
        best_fine=float(best_fine),
        best_val=float(best_val),
    )
    return best_x, float(best_val), diag

# Parameter builders matching exact original model definitions and bounds
def make_p_M0(x):
    return dict(l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
                mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=float(x[4]), beta_nuL=0.0,
                mu_cd=float(x[5]), sig_cd=float(x[6]), beta_CDL=0.0, beta_CDnu=0.0,
                logG_mu=1.05, logG_sig=0.25, kappa_G=0.0,
                k_evol=float(x[7]), z0=float(x[8]), z_c0=float(x[9]), z_sig=1.0, z_cf=0.6)

def make_p_fsrq(x, mode='M2', fix_beaming=False):
    return dict(
        l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
        mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=0.0,
        beta_nuL=0.0 if mode == 'M1' else float(x[8]),
        mu_cd=float(x[4]), sig_cd=float(x[5]),
        beta_CDL=0.0 if mode == 'M1' else float(x[9]),
        beta_CDnu=0.0,
        logG_mu=1.18, logG_sig=0.20,
        kappa_G=0.0 if (mode == 'M1' or fix_beaming) else float(x[10]),
        k_evol=float(x[6]), z0=float(x[7])
    )

def make_p_bll(x, mode='M2', apply_missing_z=True):
    if mode == 'M1':
        return dict(
            l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
            mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=0.0,
            beta_nuL=0.0, mu_cd=float(x[4]), sig_cd=float(x[5]),
            beta_CDL=0.0, beta_CDnu=0.0,
            logG_mu=0.90, logG_sig=0.28, kappa_G=0.0,
            k_evol=float(x[6]), z0=float(x[7]),
            z_c0=float(x[8]), z_sig=1.00, z_cf=float(x[9])
        )
    if not apply_missing_z:
        # 11 active dimensions (z_c0, z_cf inactive when apply_missing_z=False)
        return dict(
            l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
            mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=0.0,
            beta_nuL=float(x[8]), mu_cd=float(x[4]), sig_cd=float(x[5]),
            beta_CDL=float(x[9]), beta_CDnu=float(x[10]),
            logG_mu=0.90, logG_sig=0.28, kappa_G=0.0,
            k_evol=float(x[6]), z0=float(x[7]),
            z_c0=-0.70, z_sig=1.00, z_cf=0.90
        )
    return dict(
        l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
        mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=0.0,
        beta_nuL=float(x[10]), mu_cd=float(x[4]), sig_cd=float(x[5]),
        beta_CDL=float(x[11]), beta_CDnu=float(x[12]),
        logG_mu=0.90, logG_sig=0.28, kappa_G=0.0,
        k_evol=float(x[6]), z0=float(x[7]),
        z_c0=float(x[8]), z_sig=1.00, z_cf=float(x[9])
    )

# Worker function for parallel model/ablation optimization
def fit_job_worker(job):
    name = job['name']
    kind = job['kind']
    t0 = time.time()
    df = pd.read_csv(os.path.join(ROOT, 'data', '4lac_dr3_master.csv'))
    T = build_targets(df)

    if kind == 'M0':
        b1 = augment_base(make_base_draws(80000, seed=101))
        b2 = augment_base(make_base_draws(160000, seed=102))
        b3 = augment_base(make_base_draws(500000, seed=104))
        bnds = [(38.0, 43.5), (0.8, 4.5), (10.5, 14.5), (0.3, 2.8), (-4.0, 8.0),
                (-0.8, 0.8), (0.15, 1.0), (-2.5, 4.5), (0.15, 2.5), (-3.0, 1.5)]
        starts = [
            [41.0, 2.2, 12.1, 1.4, 3.0, -0.05, 0.50, 1.0, 0.7, -1.0],
            [42.8, 1.0, 11.7, 2.0, 5.5, -0.30, 0.50, 2.0, 1.0, -0.6],
            [39.8, 3.2, 13.0, 1.0, 0.5, +0.20, 0.40, 0.0, 0.5, -1.5],
        ]
        bx, bf_val, diag = multistart_optimize(
            lambda x: fast_eval_m0_obj(b1, T, make_p_M0(x)),
            lambda x: fast_eval_m0_obj(b2, T, make_p_M0(x)),
            starts, bnds, coarse_maxfev=450, n_polish=2,
            fine_powell1=600, fine_nm=400, fine_powell2=400,
            obj_val=lambda x: fast_eval_m0_obj(b3, T, make_p_M0(x)),
        )
        p_best = make_p_M0(bx)
        print(f"  [worker] {name:20s} done ({time.time()-t0:5.1f}s) G_val={bf_val:.1f} (fine={diag['best_fine']:.1f}, {diag['selected_tag']})", flush=True)
        return name, p_best, bf_val, diag

    if kind == 'FSRQ':
        mode = job['mode']
        p_s = job['p_s']
        ec_mode = job.get('ec_mode', True)
        fgrad = job.get('fermi_grad', 0.376)
        fixb = job.get('fix_beaming', False)
        n1 = job.get('n_coarse', 100000)
        n2 = job.get('n_fine', 350000)
        n3 = job.get('n_val', 1000000)
        b1 = augment_base(make_base_draws(n1, seed=201))
        b2 = augment_base(make_base_draws(n2, seed=202))
        b3 = augment_base(make_base_draws(n3, seed=204))
        shift_l = 1.15 if p_s == 3.0 else 0.0
        base_b = [(38.5+shift_l, 44.0+shift_l), (0.9, 5.0), (10.5, 13.5), (0.12, 1.0),
                  (-0.4, 1.3), (0.12, 0.8), (-1.5, 5.0), (0.25, 2.2)]
        if mode == 'M1':
            bnds = base_b
            starts = [
                [41.8+shift_l, 4.5, 11.87, 0.43, -0.10, 0.42, 2.05, 0.96],
                [41.3+shift_l, 2.5, 11.95, 0.42, +0.45, 0.40, 1.80, 0.88],
                [40.2+shift_l, 1.5, 12.20, 0.55, +0.20, 0.35, 0.80, 0.65],
            ]
        elif mode == 'M3':
            bnds = base_b + [(+0.30, 1.2), (-0.8, 1.2), (-0.1, 0.35)]
            starts = [
                [41.3+shift_l, 4.5, 12.04, 0.47, +0.21, 0.39, 2.35, 0.83, +0.32, +0.75, +0.06],
                [41.3+shift_l, 2.5, 11.95, 0.40, +0.45, 0.40, 1.80, 0.88, +0.31, +0.45, +0.08],
                [40.5+shift_l, 1.6, 12.30, 0.50, +0.10, 0.45, 1.00, 0.70, +0.45, +0.20, +0.12],
            ]
        else:
            mc_off = 0.0 if ec_mode else 0.20
            lb_off = 0.40 if fixb else 0.0
            full_starts = [
                [41.5+shift_l+lb_off, 4.8, 11.52, 0.15, 0.10+mc_off, 0.45, 2.8, 0.77, -0.82, 0.45, 0.16],
                [41.3+shift_l+lb_off, 2.5, 11.90, 0.30, 0.40+mc_off, 0.40, 1.8, 0.88, -0.50, 0.50, 0.12],
                [41.0+shift_l+lb_off, 3.6, 11.40, 0.18, 0.15+mc_off, 0.45, 3.2, 0.75, -1.05, 0.25, 0.20],
                [42.2+shift_l+lb_off, 1.7, 12.10, 0.42, 0.35+mc_off, 0.38, 1.2, 0.95, -0.25, 0.35, 0.08],
                [41.6+shift_l+lb_off, 4.6, 11.65, 0.16, 0.05+mc_off, 0.48, 3.6, 0.80, -0.75, 0.20, 0.14],
            ]
            if fixb:
                bnds = base_b + [(-1.4, 1.0), (-0.8, 1.2)]
                starts = [s[:10] for s in full_starts]
            else:
                bnds = base_b + [(-1.4, 1.0), (-0.8, 1.2), (-0.1, 0.35)]
                starts = full_starts
        bx, bf_val, diag = multistart_optimize(
            lambda x: fast_eval_fsrq_obj(b1, T, make_p_fsrq(x, mode, fixb), p_s=p_s, ec_mode=ec_mode, fermi_grad=fgrad, fix_beaming=fixb),
            lambda x: fast_eval_fsrq_obj(b2, T, make_p_fsrq(x, mode, fixb), p_s=p_s, ec_mode=ec_mode, fermi_grad=fgrad, fix_beaming=fixb),
            starts, bnds,
            coarse_maxfev=job.get('coarse_maxfev', 500),
            n_polish=job.get('n_polish', 2),
            fine_powell1=job.get('fine_powell1', 900),
            fine_nm=job.get('fine_nm', 700),
            fine_powell2=job.get('fine_powell2', 700),
            obj_val=lambda x: fast_eval_fsrq_obj(b3, T, make_p_fsrq(x, mode, fixb), p_s=p_s, ec_mode=ec_mode, fermi_grad=fgrad, fix_beaming=fixb),
        )
        p_best = make_p_fsrq(bx, mode, fixb)
        print(f"  [worker] {name:20s} done ({time.time()-t0:5.1f}s) G_val={bf_val:.1f} (fine={diag['best_fine']:.1f}, {diag['selected_tag']}) beta_nuL={p_best['beta_nuL']:+.3f} beta_CDL={p_best['beta_CDL']:+.3f} kG={p_best['kappa_G']:+.3f}", flush=True)
        return name, p_best, bf_val, diag

    if kind == 'BLL':
        mode = job['mode']
        p_s = job['p_s']
        fgrad = job.get('fermi_grad', 0.376)
        misz = job.get('apply_missing_z', True)
        fixb = job.get('fix_beaming', False)
        n1 = job.get('n_coarse', 100000)
        n2 = job.get('n_fine', 250000)
        n3 = job.get('n_val', 1000000)
        b1 = augment_base(make_base_draws(n1, seed=301))
        b2 = augment_base(make_base_draws(n2, seed=302))
        b3 = augment_base(make_base_draws(n3, seed=304))
        shift_lb = 0.90 if p_s == 3.0 else 0.0
        lb_off = 0.40 if fixb else 0.0
        base_b8 = [(38.0+shift_lb, 44.0+shift_lb), (0.8, 4.5), (11.5, 16.5), (0.4, 2.4),
                   (-0.9, 0.3), (0.10, 0.8), (-3.0, 3.0), (0.15, 1.5)]
        base_b = base_b8 + [(-2.5, 1.5), (0.0, 2.0)]
        if mode == 'M1':
            bnds = base_b
            starts = [
                [43.4+shift_lb, 0.85, 14.0, 1.38, -0.36, 0.37, -1.1, 0.44, -0.76, 0.75],
                [41.0+shift_lb, 1.50, 13.9, 1.25, -0.25, 0.35, -0.5, 0.45, -0.70, 0.90],
                [39.8+shift_lb, 2.50, 14.2, 1.15, -0.45, 0.30, +0.3, 0.55, -0.50, 1.10],
            ]
        elif mode == 'M3':
            bnds = base_b + [(+0.30, 1.2), (-0.8, 0.8), (-0.35, 0.35)]
            starts = [
                [41.3+shift_lb, 1.24, 14.23, 1.34, -0.32, 0.26, +0.53, 0.46, -0.69, 1.20, +0.32, 0.19, -0.14],
                [41.0+shift_lb, 1.50, 13.90, 1.25, -0.25, 0.32, -0.50, 0.45, -0.70, 0.90, +0.31, 0.15, -0.12],
                [42.5+shift_lb, 0.95, 14.40, 1.45, -0.40, 0.28, -0.80, 0.40, -0.80, 0.85, +0.45, 0.10, -0.16],
            ]
        else:
            full_starts = [
                [42.3+shift_lb+lb_off, 1.00, 13.70, 0.82, -0.25, 0.30, -0.65, 0.45, -0.75, 0.82, -0.70, 0.13, -0.08],
                [41.8+shift_lb+lb_off, 1.50, 13.90, 0.55, -0.24, 0.29, -0.30, 0.47, -0.70, 0.90, -1.15, 0.17, -0.06],
                [41.0+shift_lb+lb_off, 0.90, 13.95, 1.10, -0.26, 0.30, -0.55, 0.45, -0.72, 0.88, -0.40, 0.14, -0.08],
                [41.5+shift_lb+lb_off, 2.20, 13.60, 0.50, -0.28, 0.31, -0.10, 0.50, -0.68, 0.95, -1.40, 0.20, -0.05],
                [40.5+shift_lb+lb_off, 1.80, 14.10, 1.30, -0.30, 0.32, +0.20, 0.48, -0.65, 0.80, -0.20, 0.10, -0.10],
            ]
            if not misz:
                bnds = base_b8 + [(-1.8, 1.0), (-0.8, 0.8), (-0.35, 0.35)]
                starts = [s[:8] + s[10:] for s in full_starts]
            else:
                bnds = base_b + [(-1.8, 1.0), (-0.8, 0.8), (-0.35, 0.35)]
                starts = full_starts
        bx, bf_val, diag = multistart_optimize(
            lambda x: fast_eval_bll_obj(b1, T, make_p_bll(x, mode, misz), p_s=p_s, fermi_grad=fgrad, apply_missing_z=misz, fix_beaming=fixb, gz_w=2.0)[0],
            lambda x: fast_eval_bll_obj(b2, T, make_p_bll(x, mode, misz), p_s=p_s, fermi_grad=fgrad, apply_missing_z=misz, fix_beaming=fixb, gz_w=2.0)[0],
            starts, bnds,
            coarse_maxfev=job.get('coarse_maxfev', 500),
            n_polish=job.get('n_polish', 2),
            fine_powell1=job.get('fine_powell1', 900),
            fine_nm=job.get('fine_nm', 700),
            fine_powell2=job.get('fine_powell2', 700),
            obj_val=lambda x: fast_eval_bll_obj(b3, T, make_p_bll(x, mode, misz), p_s=p_s, fermi_grad=fgrad, apply_missing_z=misz, fix_beaming=fixb, gz_w=2.0)[0],
        )
        p_best = make_p_bll(bx, mode, misz)
        print(f"  [worker] {name:20s} done ({time.time()-t0:5.1f}s) G_val={bf_val:.1f} (fine={diag['best_fine']:.1f}, {diag['selected_tag']}) beta_nuL={p_best['beta_nuL']:+.3f} beta_CDL={p_best['beta_CDL']:+.3f} g2={p_best['g2']:.2f} s_nu={p_best['sig_nu']:.2f}", flush=True)
        return name, p_best, bf_val, diag

# Worker for full all-parameter profile-deviance scans (low-memory: optimizes on b_opt, validates on b_val)
def profile_worker(job):
    kind = job['kind']
    p_s = job['p_s']
    p_init = job['p_init']
    grid = job['grid']
    anchor_val = job['anchor']
    t0 = time.time()
    df = pd.read_csv(os.path.join(ROOT, 'data', '4lac_dr3_master.csv'))
    T = build_targets(df)

    if kind == 'FSRQ':
        b_opt = augment_base(make_base_draws(250000, seed=202))
        b_val = augment_base(make_base_draws(1000000, seed=204))
        shift_l = 1.15 if p_s == 3.0 else 0.0
        b10 = [(38.5+shift_l, 44.0+shift_l), (0.9, 5.0), (10.5, 13.5), (0.12, 1.0),
               (-0.4, 1.3), (0.12, 0.8), (-1.5, 5.0), (0.25, 2.2), (-0.8, 1.2), (-0.1, 0.35)]
        lo = np.array([b[0] for b in b10]); hi = np.array([b[1] for b in b10])
        box = [(0.0, 1.0)] * 10
        def z_to_p(z, bv):
            x = lo + z * (hi - lo)
            return dict(l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
                        mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=0.0,
                        beta_nuL=float(bv), mu_cd=float(x[4]), sig_cd=float(x[5]),
                        beta_CDL=float(x[8]), beta_CDnu=0.0,
                        logG_mu=1.18, logG_sig=0.20, kappa_G=float(x[9]),
                        k_evol=float(x[6]), z0=float(x[7]))
        x_start = np.array([p_init['l_brk'], p_init['g2'], p_init['mu_nu'], p_init['sig_nu'],
                            p_init['mu_cd'], p_init['sig_cd'], p_init['k_evol'], p_init['z0'],
                            p_init['beta_CDL'], p_init['kappa_G']])
        z_seed = np.clip((x_start - lo) / (hi - lo), 1e-4, 1.0 - 1e-4)

        left = sorted([v for v in grid if v <= anchor_val], reverse=True)
        right = sorted([v for v in grid if v > anchor_val])
        order = left + right
        z_prev = z_seed.copy()
        params_map = {}
        for bv in order:
            def obj(z):
                if np.any(z < 0.0) or np.any(z > 1.0): return 1e9
                return fast_eval_fsrq_obj(b_opt, T, z_to_p(z, bv), p_s=p_s, ec_mode=True)
            def obj_v(z):
                return fast_eval_fsrq_obj(b_val, T, z_to_p(z, bv), p_s=p_s, ec_mode=True)
            z0 = z_seed.copy() if (len(right) > 0 and bv == right[0]) else z_prev.copy()
            r1 = optimize.minimize(obj, z0, method='Powell', bounds=box, options={'maxfev': 650, 'ftol': 2e-4, 'xtol': 5e-4})
            z1 = np.clip(r1.x, 0.0, 1.0)
            simp = np.tile(z1, (11, 1))
            for j in range(10):
                simp[j + 1, j] = np.clip(z1[j] + (0.04 if z1[j] < 0.92 else -0.04), 0.0, 1.0)
            r2 = optimize.minimize(obj, z1, method='Nelder-Mead',
                                   options={'initial_simplex': simp, 'maxfev': 350, 'xatol': 1e-3, 'fatol': 1e-2, 'adaptive': True})
            z2 = np.clip(r2.x, 0.0, 1.0)
            v1, v2 = obj_v(z1), obj_v(z2)
            z_best, v_best = (z2, v2) if v2 < v1 else (z1, v1)
            z_prev = z_best.copy()
            params_map[bv] = z_to_p(z_best, bv)
            print(f"  [prof FSRQ p={p_s:.0f}] bv={bv:+.2f} ({time.time()-t0:4.0f}s): G_opt={min(r1.fun, r2.fun):5.1f} G_val={v_best:5.1f}", flush=True)
        return job['key'], kind, p_s, [(bv, params_map[bv]) for bv in sorted(grid)]

    if kind == 'BLL':
        b_opt = augment_base(make_base_draws(200000, seed=302))
        b_val = augment_base(make_base_draws(1000000, seed=304))
        shift_lb = 0.90 if p_s == 3.0 else 0.0
        b12 = [(38.0+shift_lb, 44.0+shift_lb), (0.8, 4.5), (11.5, 16.5), (0.4, 2.4),
               (-0.9, 0.3), (0.10, 0.8), (-3.0, 3.0), (0.15, 1.5),
               (-2.5, 1.5), (0.0, 2.0), (-0.8, 0.8), (-0.35, 0.35)]
        lo = np.array([b[0] for b in b12]); hi = np.array([b[1] for b in b12])
        box = [(0.0, 1.0)] * 12
        def z_to_p(z, bv):
            x = lo + z * (hi - lo)
            return dict(l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
                        mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=0.0,
                        beta_nuL=float(bv), mu_cd=float(x[4]), sig_cd=float(x[5]),
                        beta_CDL=float(x[10]), beta_CDnu=float(x[11]),
                        logG_mu=0.90, logG_sig=0.28, kappa_G=0.0,
                        k_evol=float(x[6]), z0=float(x[7]),
                        z_c0=float(x[8]), z_sig=1.00, z_cf=float(x[9]))
        x_start = np.array([p_init['l_brk'], p_init['g2'], p_init['mu_nu'], p_init['sig_nu'],
                            p_init['mu_cd'], p_init['sig_cd'], p_init['k_evol'], p_init['z0'],
                            p_init['z_c0'], p_init['z_cf'], p_init['beta_CDL'], p_init['beta_CDnu']])
        z_seed = np.clip((x_start - lo) / (hi - lo), 1e-4, 1.0 - 1e-4)

        left = sorted([v for v in grid if v <= anchor_val], reverse=True)
        right = sorted([v for v in grid if v > anchor_val])
        order = left + right
        z_prev = z_seed.copy()
        params_map = {}
        for bv in order:
            def obj(z):
                if np.any(z < 0.0) or np.any(z > 1.0): return 1e9
                return fast_eval_bll_obj(b_opt, T, z_to_p(z, bv), p_s=p_s, gz_w=2.0)[0]
            def obj_v(z):
                return fast_eval_bll_obj(b_val, T, z_to_p(z, bv), p_s=p_s, gz_w=2.0)[0]
            z0 = z_seed.copy() if (len(right) > 0 and bv == right[0]) else z_prev.copy()
            r1 = optimize.minimize(obj, z0, method='Powell', bounds=box, options={'maxfev': 650, 'ftol': 2e-4, 'xtol': 5e-4})
            z1 = np.clip(r1.x, 0.0, 1.0)
            simp = np.tile(z1, (13, 1))
            for j in range(12):
                simp[j + 1, j] = np.clip(z1[j] + (0.04 if z1[j] < 0.92 else -0.04), 0.0, 1.0)
            r2 = optimize.minimize(obj, z1, method='Nelder-Mead',
                                   options={'initial_simplex': simp, 'maxfev': 350, 'xatol': 1e-3, 'fatol': 1e-2, 'adaptive': True})
            z2 = np.clip(r2.x, 0.0, 1.0)
            v1, v2 = obj_v(z1), obj_v(z2)
            z_best, v_best = (z2, v2) if v2 < v1 else (z1, v1)
            z_prev = z_best.copy()
            params_map[bv] = z_to_p(z_best, bv)
            print(f"  [prof BLL  p={p_s:.0f}] bv={bv:+.2f} ({time.time()-t0:4.0f}s): G_opt={min(r1.fun, r2.fun):5.1f} G_val={v_best:5.1f}", flush=True)
        return job['key'], kind, p_s, [(bv, params_map[bv]) for bv in sorted(grid)]

def unweighted_crosscheck(pf, pb, n_raw=5000000, seed=4242):
    """Independent brute-force unweighted rejection-sampling check of importance weights (N_raw=5M)."""
    rng = np.random.default_rng(seed)
    out = {}
    for name, is_f, p, ec in [('FSRQ', True, pf, True), ('BLL', False, pb, False)]:
        w_z = DV_GRID * ((1.0 + Z_GRID)**p['k_evol']) * np.exp(-Z_GRID / p['z0'])
        cz = np.cumsum(w_z); cz /= cz[-1]
        z = np.interp(rng.random(n_raw), cz, Z_GRID)
        l4p = np.interp(z, Z_GRID, LOG_4PIDL2_GRID)
        lg = np.linspace(36.0, 46.0, 600)
        dx_g = lg - p['l_brk']
        pl = 1.0 / (np.exp(np.clip(p['g1']*dx_g*LN10, -50, 50)) + np.exp(np.clip(p['g2']*dx_g*LN10, -50, 50)))
        cl = np.cumsum(pl); cl /= cl[-1]
        logL_p = np.interp(rng.random(n_raw), cl, lg)
        dx = logL_p - p['l_brk']
        c_min = np.cos(np.deg2rad(40.0))
        cos_th = c_min + (1.0 - c_min) * rng.random(n_raw)
        G = np.clip(10.0**(p['logG_mu'] + p['logG_sig']*rng.normal(0, 1, n_raw) + p.get('kappa_G',0.0)*dx), 1.3, 55.0)
        delta = 1.0 / (G * (1.0 - np.sqrt(1.0 - 1.0/G**2) * cos_th))
        log_d = np.log10(delta)
        log_nu_p = p['mu_nu'] + p['beta_nuL']*dx + rng.normal(0.0, p['sig_nu'], n_raw)
        log_CD_int = p['mu_cd'] + p['beta_CDL']*dx + p.get('beta_CDnu',0.0)*(log_nu_p - p['mu_nu']) + rng.normal(0.0, p['sig_cd'], n_raw)
        log_nu_rest = log_nu_p + log_d
        log_nu_obs = log_nu_rest - np.log10(1.0 + z)
        log_Lsyn = logL_p + 4.0 * log_d + rng.normal(0.0, 0.20, n_raw)
        log_CD_obs = log_CD_int + (2.0*(log_d - np.log10(G)) if (is_f and ec) else 0.0)
        log_Lic = log_Lsyn + log_CD_obs
        if is_f:
            gp = np.clip(2.924 - 0.036*log_nu_obs + rng.normal(0, 0.194, n_raw), 1.5, 3.1)
            bc = 2.475 - 0.833*gp + rng.normal(0, 0.150, n_raw)
        else:
            gp = np.clip(3.504 - 0.100*log_nu_obs + rng.normal(0, 0.162, n_raw), 1.3, 2.9)
            bc = 0.676 + rng.normal(0, 0.146, n_raw)
        log_Fg = (log_Lic - l4p) + bc
        log_Lg = log_Fg + l4p + (gp - 2.0)*np.log10(1.0 + z)
        p_det = 0.5*(1.0 + special.erf((log_Fg - (-11.95 + 0.376*(gp - 2.2)))/(np.sqrt(2.0)*0.16)))
        det = rng.random(n_raw) < p_det
        if not is_f:
            lh = rng.normal(44.15, 0.25, det.sum())
            lo = log_Lsyn[det] - 0.14*(log_nu_rest[det] - (14.66 + np.log10(1.0 + z[det])))**2
            lfo = np.log10(10**lh + 10**lo) - l4p[det]
            sc = (lh - lo - p['z_c0'])/p['z_sig'] + p['z_cf']*(lfo + 12.2)
            hz = rng.random(det.sum()) < 0.5*(1.0 + special.erf(sc/np.sqrt(2.0)))
        else:
            hz = np.ones(det.sum(), dtype=bool)
        b_ls = stats.linregress(log_nu_rest[det][hz], log_Lsyn[det][hz]).slope
        b_lg = stats.linregress(log_nu_rest[det][hz], log_Lg[det][hz]).slope
        b_cd = stats.linregress(log_nu_obs[det], log_CD_obs[det]).slope
        out[name] = dict(n_det=int(det.sum()), f_z=float(hz.mean()), b_Ls_nu=float(b_ls), b_Lg_nu=float(b_lg), b_CD_nu=float(b_cd))
    return out

def main():
    t0 = time.time()
    df = pd.read_csv(os.path.join(ROOT, 'data', '4lac_dr3_master.csv'))
    T = build_targets(df)

    # 1. Parallel multi-start converged optimization of all 5 models + 4 refitted ablations (2 CPU cores)
    fit_jobs = [
        dict(name='M2_fsrq',      kind='FSRQ', mode='M2', p_s=4.0, ec_mode=True,  n_coarse=100000, n_fine=350000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='M2_bll',       kind='BLL',  mode='M2', p_s=4.0,                n_coarse=100000, n_fine=250000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='M2c_fsrq',     kind='FSRQ', mode='M2', p_s=3.0, ec_mode=True,  n_coarse=100000, n_fine=350000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='M2c_bll',      kind='BLL',  mode='M2', p_s=3.0,                n_coarse=100000, n_fine=250000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='noEC_fsrq',    kind='FSRQ', mode='M2', p_s=4.0, ec_mode=False, n_coarse=200000, n_fine=400000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='noBeam_fsrq',  kind='FSRQ', mode='M2', p_s=4.0, ec_mode=True,  fix_beaming=True, n_coarse=100000, n_fine=350000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='noBeam_bll',   kind='BLL',  mode='M2', p_s=4.0,                fix_beaming=True, n_coarse=100000, n_fine=250000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='noMisZ_bll',   kind='BLL',  mode='M2', p_s=4.0, apply_missing_z=False, n_coarse=100000, n_fine=250000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='noFGrad_fsrq', kind='FSRQ', mode='M2', p_s=4.0, ec_mode=True,  fermi_grad=0.0, n_coarse=100000, n_fine=350000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='noFGrad_bll',  kind='BLL',  mode='M2', p_s=4.0,                fermi_grad=0.0, n_coarse=100000, n_fine=250000, n_val=1000000, coarse_maxfev=500, n_polish=2, fine_powell1=900, fine_nm=700, fine_powell2=700),
        dict(name='M1_fsrq',      kind='FSRQ', mode='M1', p_s=4.0, ec_mode=True,  n_coarse=80000,  n_fine=250000, n_val=1000000, coarse_maxfev=450, n_polish=2, fine_powell1=700, fine_nm=500, fine_powell2=500),
        dict(name='M1_bll',       kind='BLL',  mode='M1', p_s=4.0,                n_coarse=80000,  n_fine=250000, n_val=1000000, coarse_maxfev=450, n_polish=2, fine_powell1=700, fine_nm=500, fine_powell2=500),
        dict(name='M3_fsrq',      kind='FSRQ', mode='M3', p_s=4.0, ec_mode=True,  n_coarse=80000,  n_fine=250000, n_val=1000000, coarse_maxfev=450, n_polish=2, fine_powell1=700, fine_nm=500, fine_powell2=500),
        dict(name='M3_bll',       kind='BLL',  mode='M3', p_s=4.0,                n_coarse=80000,  n_fine=250000, n_val=1000000, coarse_maxfev=450, n_polish=2, fine_powell1=700, fine_nm=500, fine_powell2=500),
        dict(name='M0',           kind='M0'),
    ]

    print(f"Running {len(fit_jobs)} converged multi-start fits across 2 CPU cores...", flush=True)
    params = {}
    opt_vals = {}
    ms_diag = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for name, p_best, g_opt, diag in ex.map(fit_job_worker, fit_jobs):
            params[name] = p_best
            opt_vals[name] = float(g_opt)
            ms_diag[name] = diag
    print(f"All {len(fit_jobs)} fits completed in {time.time()-t0:.1f} s.", flush=True)

    # 1b. Deterministic sibling cross-polish validated on independent b_val (prevents trapped basins)
    def cross_polish_fsrq(b_fine, b_val, target_key, ec_t, fgrad_t, alt_keys):
        bf_p4 = [(38.5, 44.0), (0.9, 5.0), (10.5, 13.5), (0.12, 1.0), (-0.4, 1.3), (0.12, 0.8),
                 (-1.5, 5.0), (0.25, 2.2), (-1.4, 1.0), (-0.8, 1.2), (-0.1, 0.35)]
        lo_f = np.array([b[0] for b in bf_p4]); hi_f = np.array([b[1] for b in bf_p4])
        def p2x(p):
            return np.array([p['l_brk'], p['g2'], p['mu_nu'], p['sig_nu'], p['mu_cd'], p['sig_cd'],
                             p['k_evol'], p['z0'], p['beta_nuL'], p['beta_CDL'], p['kappa_G']])
        g_cur_v = fast_eval_fsrq_obj(b_val, T, params[target_key], p_s=4.0, ec_mode=ec_t, fermi_grad=fgrad_t)
        for ak in alt_keys:
            z0 = np.clip((p2x(params[ak]) - lo_f) / (hi_f - lo_f), 1e-4, 1.0 - 1e-4)
            r_xp = optimize.minimize(
                lambda z: 1e9 if (np.any(z < 0) or np.any(z > 1)) else fast_eval_fsrq_obj(b_fine, T, make_p_fsrq(lo_f + z*(hi_f-lo_f), 'M2'), p_s=4.0, ec_mode=ec_t, fermi_grad=fgrad_t),
                z0, method='Powell', bounds=[(0.0, 1.0)]*11, options={'maxfev': 700, 'ftol': 1e-4, 'xtol': 1e-4}
            )
            p_cand = make_p_fsrq(lo_f + np.clip(r_xp.x, 0.0, 1.0)*(hi_f-lo_f), 'M2')
            g_cand_v = fast_eval_fsrq_obj(b_val, T, p_cand, p_s=4.0, ec_mode=ec_t, fermi_grad=fgrad_t)
            if g_cand_v < g_cur_v - 0.5:
                print(f"  [cross-polish] {target_key} <- {ak}: G_val {g_cur_v:.1f} -> {g_cand_v:.1f} (beta_nuL={p_cand['beta_nuL']:+.3f})", flush=True)
                params[target_key] = p_cand
                opt_vals[target_key] = float(g_cand_v)
                g_cur_v = g_cand_v

    def cross_polish_bll(b_fine, b_val, target_key, fgrad_t, misz_t, alt_keys):
        bb_p4 = [(38.0, 44.0), (0.8, 4.5), (11.5, 16.5), (0.4, 2.4), (-0.9, 0.3), (0.10, 0.8),
                 (-3.0, 3.0), (0.15, 1.5)]
        if misz_t:
            bnds = bb_p4 + [(-2.5, 1.5), (0.0, 2.0), (-1.8, 1.0), (-0.8, 0.8), (-0.35, 0.35)]
            def p2x(p):
                return np.array([p['l_brk'], p['g2'], p['mu_nu'], p['sig_nu'], p['mu_cd'], p['sig_cd'],
                                 p['k_evol'], p['z0'], p['z_c0'], p['z_cf'], p['beta_nuL'], p['beta_CDL'], p['beta_CDnu']])
        else:
            bnds = bb_p4 + [(-1.8, 1.0), (-0.8, 0.8), (-0.35, 0.35)]
            def p2x(p):
                return np.array([p['l_brk'], p['g2'], p['mu_nu'], p['sig_nu'], p['mu_cd'], p['sig_cd'],
                                 p['k_evol'], p['z0'], p['beta_nuL'], p['beta_CDL'], p['beta_CDnu']])
        lo_b = np.array([b[0] for b in bnds]); hi_b = np.array([b[1] for b in bnds]); d = len(bnds)
        g_cur_v = fast_eval_bll_obj(b_val, T, params[target_key], p_s=4.0, fermi_grad=fgrad_t, apply_missing_z=misz_t, gz_w=2.0)[0]
        for ak in alt_keys:
            z0 = np.clip((p2x(params[ak]) - lo_b) / (hi_b - lo_b), 1e-4, 1.0 - 1e-4)
            r_xp = optimize.minimize(
                lambda z: 1e9 if (np.any(z < 0) or np.any(z > 1)) else fast_eval_bll_obj(b_fine, T, make_p_bll(lo_b + z*(hi_b-lo_b), 'M2', misz_t), p_s=4.0, fermi_grad=fgrad_t, apply_missing_z=misz_t, gz_w=2.0)[0],
                z0, method='Powell', bounds=[(0.0, 1.0)]*d, options={'maxfev': 700, 'ftol': 1e-4, 'xtol': 1e-4}
            )
            p_cand = make_p_bll(lo_b + np.clip(r_xp.x, 0.0, 1.0)*(hi_b-lo_b), 'M2', misz_t)
            g_cand_v = fast_eval_bll_obj(b_val, T, p_cand, p_s=4.0, fermi_grad=fgrad_t, apply_missing_z=misz_t, gz_w=2.0)[0]
            if g_cand_v < g_cur_v - 0.5:
                print(f"  [cross-polish] {target_key} <- {ak}: G_val {g_cur_v:.1f} -> {g_cand_v:.1f} (beta_nuL={p_cand['beta_nuL']:+.3f})", flush=True)
                params[target_key] = p_cand
                opt_vals[target_key] = float(g_cand_v)
                g_cur_v = g_cand_v

    b_f_fine = augment_base(make_base_draws(350000, seed=202))
    b_f_val  = augment_base(make_base_draws(1000000, seed=204))
    cross_polish_fsrq(b_f_fine, b_f_val, 'M2_fsrq',      True,  0.376, ['noFGrad_fsrq', 'noEC_fsrq'])
    cross_polish_fsrq(b_f_fine, b_f_val, 'noFGrad_fsrq', True,  0.0,   ['M2_fsrq'])
    cross_polish_fsrq(b_f_fine, b_f_val, 'noEC_fsrq',    False, 0.376, ['M2_fsrq'])
    del b_f_fine, b_f_val; _gc.collect()

    b_b_fine = augment_base(make_base_draws(250000, seed=302))
    b_b_val  = augment_base(make_base_draws(1000000, seed=304))
    cross_polish_bll(b_b_fine, b_b_val, 'M2_bll',      0.376, True,  ['noFGrad_bll'])
    cross_polish_bll(b_b_fine, b_b_val, 'noFGrad_bll', 0.0,   True,  ['M2_bll'])
    cross_polish_bll(b_b_fine, b_b_val, 'noMisZ_bll',  0.376, False, ['M2_bll'])
    del b_b_fine, b_b_val; _gc.collect()

    # 2. Full all-parameter profile-deviance scans FIRST (while main process holds minimal RAM!)
    print("\n========================================================================")
    print("FULL ALL-PARAMETER PROFILE-DEVIANCE SCANS (INCLUDING BLL G_z)")
    print("========================================================================", flush=True)
    grid_bll  = [-1.6, -1.4, -1.2, -1.0, -0.8, -0.65, -0.5, -0.35, -0.2, 0.0, +0.25, +0.5]
    grid_fsrq = [-1.2, -1.0, -0.85, -0.7, -0.55, -0.4, -0.2, 0.0, +0.2, +0.4]
    anc_bll  = min(grid_bll,  key=lambda v: abs(v - params['M2_bll']['beta_nuL']))
    anc_fsrq = min(grid_fsrq, key=lambda v: abs(v - params['M2_fsrq']['beta_nuL']))
    prof_jobs = [
        dict(key='profile_bll', kind='BLL', p_s=4.0, p_init=params['M2_bll'],
             grid=grid_bll, anchor=anc_bll),
        dict(key='profile_fsrq', kind='FSRQ', p_s=4.0, p_init=params['M2_fsrq'],
             grid=grid_fsrq, anchor=anc_fsrq),
    ]
    raw_profiles = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for key, kind, ps, plist in ex.map(profile_worker, prof_jobs):
            raw_profiles[key] = (kind, ps, plist)
    _gc.collect()

    # 2b. Profile-to-unconstrained consistency check + post-profile sibling sync on 1M validation draws
    b_f_fine = augment_base(make_base_draws(350000, seed=202))
    b_f_val  = augment_base(make_base_draws(1000000, seed=204))
    best_pf_val, best_pf_p = min((fast_eval_fsrq_obj(b_f_val, T, pt, p_s=4.0, ec_mode=True), pt) for _, pt in raw_profiles['profile_fsrq'][2])
    cur_f_val = fast_eval_fsrq_obj(b_f_val, T, params['M2_fsrq'], p_s=4.0, ec_mode=True)
    if best_pf_val < cur_f_val - 0.5:
        params['_tmp_prof_f'] = best_pf_p
        cross_polish_fsrq(b_f_fine, b_f_val, 'M2_fsrq', True, 0.376, ['_tmp_prof_f'])
        del params['_tmp_prof_f']
        cross_polish_fsrq(b_f_fine, b_f_val, 'noFGrad_fsrq', True, 0.0, ['M2_fsrq'])
        cross_polish_fsrq(b_f_fine, b_f_val, 'noEC_fsrq', False, 0.376, ['M2_fsrq'])
    del b_f_fine, b_f_val; _gc.collect()

    b_b_fine = augment_base(make_base_draws(250000, seed=302))
    b_b_val  = augment_base(make_base_draws(1000000, seed=304))
    best_pb_val, best_pb_p = min((fast_eval_bll_obj(b_b_val, T, pt, p_s=4.0, gz_w=2.0)[0], pt) for _, pt in raw_profiles['profile_bll'][2])
    cur_b_val = fast_eval_bll_obj(b_b_val, T, params['M2_bll'], p_s=4.0, gz_w=2.0)[0]
    if best_pb_val < cur_b_val - 0.5:
        params['_tmp_prof_b'] = best_pb_p
        cross_polish_bll(b_b_fine, b_b_val, 'M2_bll', 0.376, True, ['_tmp_prof_b'])
        del params['_tmp_prof_b']
        cross_polish_bll(b_b_fine, b_b_val, 'noFGrad_bll', 0.0, True, ['M2_bll'])
        cross_polish_bll(b_b_fine, b_b_val, 'noMisZ_bll', 0.376, False, ['M2_bll'])
    del b_b_fine, b_b_val; _gc.collect()

    # 3. Exact evaluation on N_sim = 1,000,000 draws (seeds 9001/9002)
    base_ev_f = augment_base(make_base_draws(1000000, seed=9001))
    base_ev_b = augment_base(make_base_draws(1000000, seed=9002))

    def eval_pair(bf, bb, pf, pb, p_s=4.0, single=False, ec=True, fgrad=0.376, misz=True, fixb=False, do_w1=True):
        if single:
            s = forward_class_weighted(bb, False, pf, p_s=p_s, ec_mode=False, fermi_grad=fgrad, apply_missing_z=misz, fix_beaming=fixb)
            return evaluate_weighted(s, T, single_pop=True, do_w1=do_w1), s
        sf = forward_class_weighted(bf, True, pf, p_s=p_s, ec_mode=ec, fermi_grad=fgrad, apply_missing_z=misz, fix_beaming=fixb)
        sb = forward_class_weighted(bb, False, pb, p_s=p_s, ec_mode=False, fermi_grad=fgrad, apply_missing_z=misz, fix_beaming=fixb)
        sc = combine_weighted(sf, sb, T['fsrq_frac'])
        return evaluate_weighted(sc, T, single_pop=False, do_w1=do_w1), sc

    model_specs = [
        ('M0_giommi',            params['M0'],           None,                  4.0, True,  False, 0.376, True,  False),
        ('M1_dichot_flat',       params['M1_fsrq'],      params['M1_bll'],      4.0, False, True,  0.376, True,  False),
        ('M2_full_blob',         params['M2_fsrq'],      params['M2_bll'],      4.0, False, True,  0.376, True,  False),
        ('M3_pos_constr',        params['M3_fsrq'],      params['M3_bll'],      4.0, False, True,  0.376, True,  False),
        ('M2_full_cont',         params['M2c_fsrq'],     params['M2c_bll'],     3.0, False, True,  0.376, True,  False),
        ('M2_noFermiGrad_refit', params['noFGrad_fsrq'], params['noFGrad_bll'], 4.0, False, True,  0.0,   True,  False),
        ('M2_noMissingZ_refit',  params['M2_fsrq'],      params['noMisZ_bll'],  4.0, False, True,  0.376, False, False),
        ('M2_noECboost_refit',   params['noEC_fsrq'],    params['M2_bll'],      4.0, False, False, 0.376, True,  False),
        ('M2_noBeaming_refit',   params['noBeam_fsrq'],  params['noBeam_bll'],  4.0, False, True,  0.376, True,  True),
        ('M2_noFermiGrad_fixed', params['M2_fsrq'],      params['M2_bll'],      4.0, False, True,  0.0,   True,  False),
        ('M2_noMissingZ_fixed',  params['M2_fsrq'],      params['M2_bll'],      4.0, False, True,  0.376, False, False),
        ('M2_noECboost_fixed',   params['M2_fsrq'],      params['M2_bll'],      4.0, False, False, 0.376, True,  False),
        ('M2_noBeaming_fixed',   params['M2_fsrq'],      params['M2_bll'],      4.0, False, True,  0.376, True,  True),
    ]

    evals = {}
    sim_M2 = None
    for nm, pf, pb, ps, single, ec, fg, mz, fb in model_specs:
        ev1, sim1 = eval_pair(base_ev_f, base_ev_b, pf, pb, p_s=ps, single=single, ec=ec, fgrad=fg, misz=mz, fixb=fb, do_w1=True)
        evals[nm] = ev1
        if nm == 'M2_full_blob':
            sim_M2 = sim1

    # Evaluate all 4 profiles on 1M draws (and record slopes/params)
    profiles = {}
    for key, (kind, ps, plist) in raw_profiles.items():
        rows = []
        for bv, pt in plist:
            if kind == 'FSRQ':
                g1m = fast_eval_fsrq_obj(base_ev_f, T, pt, p_s=ps, ec_mode=True)
                sev = forward_class_weighted(base_ev_f, True, pt, p_s=ps, ec_mode=True)
                sl_ls, _ = w_linregress(sev['log_nu_rest'], sev['log_Lsyn'], sev['w_hasz'])
                sl_lg, _ = w_linregress(sev['log_nu_rest'], sev['log_Lgamma'], sev['w_hasz'])
                sl_cd, _ = w_linregress(sev['log_nu_obs'], sev['log_CD_obs'], sev['w_det'])
                rows.append(dict(beta_nuL=float(bv), G_fsrq=float(g1m),
                                 pred_obs_b_Ls_nu=float(sl_ls), pred_obs_b_Lg_nu=float(sl_lg), pred_obs_b_CD_nu=float(sl_cd),
                                 beta_CDL=float(pt['beta_CDL']), kappa_G=float(pt['kappa_G']),
                                 g2=float(pt['g2']), sig_nu=float(pt['sig_nu']), l_brk=float(pt['l_brk'])))
            else:
                g1m_obj, g1m_2d, gz1m = fast_eval_bll_obj(base_ev_b, T, pt, p_s=ps, gz_w=2.0)
                sev = forward_class_weighted(base_ev_b, False, pt, p_s=ps, ec_mode=False)
                sl_ls, _ = w_linregress(sev['log_nu_rest'], sev['log_Lsyn'], sev['w_hasz'])
                sl_lg, _ = w_linregress(sev['log_nu_rest'], sev['log_Lgamma'], sev['w_hasz'])
                sl_cd, _ = w_linregress(sev['log_nu_obs'], sev['log_CD_obs'], sev['w_det'])
                fz = float(np.sum(sev['w_hasz']) / np.sum(sev['w_det']))
                rows.append(dict(beta_nuL=float(bv), G_bll_obj=float(g1m_obj), G_bll_cls=float(g1m_2d + gz1m),
                                 G_bll_2D=float(g1m_2d), G_z=float(gz1m),
                                 pred_obs_b_Ls_nu=float(sl_ls), pred_obs_b_Lg_nu=float(sl_lg),
                                 pred_obs_b_CD_nu=float(sl_cd), f_z=fz,
                                 g2=float(pt['g2']), sig_nu=float(pt['sig_nu']), l_brk=float(pt['l_brk']),
                                 beta_CDL=float(pt['beta_CDL']), beta_CDnu=float(pt['beta_CDnu']),
                                 z_c0=float(pt['z_c0']), z_cf=float(pt['z_cf'])))
        profiles[key] = rows

    # End-to-end closure test before freeing sim_M2 & 1M draws
    print("\n========================================================================")
    print("END-TO-END CLOSURE TEST: M2_full_blob + RADIO ERRORS + HSP DECELERATION")
    print("========================================================================")
    rng_cl = np.random.default_rng(9999)
    closure = {}
    for cl_name, is_f in [('FSRQ', True), ('BLL', False)]:
        m = sim_M2['is_fsrq'] == is_f
        w = sim_M2['w_hasz'][m]; w = w / w.sum()
        idx = rng_cl.choice(np.where(m)[0], size=40000, p=w)
        fsyn = sim_M2['log_nuFnu_syn'][idx]
        idx = idx[fsyn >= np.percentile(fsyn, 70)]
        x_o = sim_M2['log_nu_rest'][idx]
        y_o = sim_M2['log_Lsyn'][idx]
        d_tr = sim_M2['log_d'][idx]
        n_s = len(x_o)
        if is_f:
            d_rad = d_tr
            se1, se2 = 0.364, 0.364
        else:
            d_rad = d_tr - 0.30 * np.maximum(x_o - 13.5, 0.0)
            se1, se2 = 0.356, 0.310
        d1 = d_rad + rng_cl.normal(0.0, se1, n_s)
        d2 = d_rad + rng_cl.normal(0.0, se2, n_s)
        b_true = stats.linregress(x_o - d_tr, y_o - 4.0*d_tr).slope
        b_obs = stats.linregress(x_o, y_o).slope
        b_n1 = stats.linregress(x_o - d1, y_o - 4.0*d1).slope
        b_n2 = stats.linregress(x_o - d2, y_o - 4.0*d2).slope
        x1, x2, y1, y2 = x_o - d1, x_o - d2, y_o - 4.0*d1, y_o - 4.0*d2
        b_iv = 0.5*(np.cov(x1,y2,ddof=1)[0,1] + np.cov(x2,y1,ddof=1)[0,1]) / np.cov(x1,x2,ddof=1)[0,1]
        closure[cl_name] = dict(b_true_det=float(b_true), b_obs=float(b_obs), b_naive_moj=float(b_n1), b_naive_ovr=float(b_n2), b_iv=float(b_iv))
        print(f"  [{cl_name:4s}] True jet-frame b={b_true:+.3f} | Obs b={b_obs:+.3f} | Naive MOJ={b_n1:+.3f}, OVRO={b_n2:+.3f} | IV={b_iv:+.3f}")

    del base_ev_f, base_ev_b, sim_M2
    _gc.collect()

    # 4. Independent 2,000,000 draw cross-check for all models, ablations, and profiles (low-RAM sequential)
    base_ev2_f = augment_base(make_base_draws(2000000, seed=7000 + 2000))
    base_ev2_b = augment_base(make_base_draws(2000000, seed=8000 + 2000))
    evals_2M = {}
    for nm, pf, pb, ps, single, ec, fg, mz, fb in model_specs:
        ev2, _ = eval_pair(base_ev2_f, base_ev2_b, pf, pb, p_s=ps, single=single, ec=ec, fgrad=fg, misz=mz, fixb=fb, do_w1=False)
        evals_2M[nm] = dict(G_all=ev2['G_all'], G_cls=ev2['G_cls'], G_cls_2D=ev2['G_cls_2D'],
                            G_fsrq=ev2['G_fsrq'], G_bll_2D=ev2['G_bll_2D'], G_bll_obj=ev2['G_bll_obj'],
                            G_z=ev2['G_z'], n_eff_f=ev2['n_eff_f'], n_eff_b=ev2['n_eff_b'])
    for key, (kind, ps, plist) in raw_profiles.items():
        for row, (bv, pt) in zip(profiles[key], plist):
            if kind == 'FSRQ':
                row['G_fsrq_2M'] = float(fast_eval_fsrq_obj(base_ev2_f, T, pt, p_s=ps, ec_mode=True))
            else:
                g2m_obj, g2m_2d, gz2m = fast_eval_bll_obj(base_ev2_b, T, pt, p_s=ps, gz_w=2.0)
                row['G_bll_obj_2M'] = float(g2m_obj)
                row['G_bll_cls_2M'] = float(g2m_2d + gz2m)
    del base_ev2_f, base_ev2_b
    _gc.collect()

    print("\n========================================================================")
    print("CONVERGED BEST-FIT JET-FRAME PARAMETERS")
    print("========================================================================")
    for nm, fk, bk in [
        ('M1 (flat)', 'M1_fsrq', 'M1_bll'),
        ('M2 (blob p_s=4)', 'M2_fsrq', 'M2_bll'),
        ('M2_cont (jet p_s=3)', 'M2c_fsrq', 'M2c_bll'),
        ('M3 (pos >= +0.3)', 'M3_fsrq', 'M3_bll'),
        ('noECboost_refit', 'noEC_fsrq', 'M2_bll'),
        ('noBeaming_refit', 'noBeam_fsrq', 'noBeam_bll'),
        ('noFermiGrad_refit', 'noFGrad_fsrq', 'noFGrad_bll'),
        ('noMissingZ_refit', 'M2_fsrq', 'noMisZ_bll'),
    ]:
        pf, pb = params[fk], params[bk]
        print(f"  [{nm}]")
        print(f"    FSRQ: beta_nuL={pf['beta_nuL']:+.3f}, beta_CD_com={pf['beta_CDL']:+.3f}, kappa_G={pf['kappa_G']:+.3f}, beta_CD_AGN={pf['beta_CDL']-2*pf['kappa_G']:+.3f} | mu_nu={pf['mu_nu']:.2f}, sig_nu={pf['sig_nu']:.2f}, mu_cd={pf['mu_cd']:+.2f}, sig_cd={pf['sig_cd']:.2f}, l_brk={pf['l_brk']:.2f}, g2={pf['g2']:.2f}, k_ev={pf['k_evol']:.2f}, z0={pf['z0']:.2f}")
        print(f"    BLL : beta_nuL={pb['beta_nuL']:+.3f}, beta_CDL={pb['beta_CDL']:+.3f}, beta_CDnu={pb['beta_CDnu']:+.3f} | mu_nu={pb['mu_nu']:.2f}, sig_nu={pb['sig_nu']:.2f}, mu_cd={pb['mu_cd']:+.2f}, sig_cd={pb['sig_cd']:.2f}, l_brk={pb['l_brk']:.2f}, g2={pb['g2']:.2f}, k_ev={pb['k_evol']:.2f}, z0={pb['z0']:.2f}, z_c0={pb['z_c0']:.2f}, z_cf={pb['z_cf']:.2f}")

    print("\n========================================================================")
    print("5-MODEL COMPARISON & REFITTED OBSERVATIONAL ABLATIONS (N_sim = 1,000,000)")
    print("========================================================================")
    hdr = f"{'Model':21s} | {'G_all':7s} {'G_cls':7s} {'G_f':6s} {'G_b_o':6s} {'W_all':6s} {'W_cls':6s} | {'All Ls~nu':12s} {'All Lg~nu':12s} {'FSRQ Ls~nu':12s} {'BLL Ls~nu':12s} {'BLL Lg~nu':12s} {'f_z':5s}"
    print(hdr)
    print("-" * len(hdr))
    def fsr(sr):
        return f"{'---':>12s}" if sr is None else f"{sr[0]:+.3f}({sr[1]:+.2f})"
    r_al = stats.linregress(*T['raw']['all_nu_Lsyn']); r_ag = stats.linregress(*T['raw']['all_nu_Lgam'])
    r_fl = stats.linregress(*T['raw']['fsrq_nu_Lsyn'])
    r_bl = stats.linregress(*T['raw']['bll_nu_Lsyn']); r_bg = stats.linregress(*T['raw']['bll_nu_Lgam'])
    print(f"{'4LAC-DR3 OBS':21s} | {'0.0':>7s} {'0.0':>7s} {'0.0':>6s} {'0.0':>6s} {'0.000':>6s} {'0.000':>6s} | {fsr((r_al.slope,r_al.rvalue))} {fsr((r_ag.slope,r_ag.rvalue))} {fsr((r_fl.slope,r_fl.rvalue))} {fsr((r_bl.slope,r_bl.rvalue))} {fsr((r_bg.slope,r_bg.rvalue))} {T['bll_hz_k'].sum()/T['bll_hz_n'].sum():5.3f}")
    for nm, ev in evals.items():
        sl = ev['slopes']
        gc = f"{ev['G_cls']:7.1f}" if ev['G_cls'] is not None else f"{'---':>7s}"
        gf = f"{ev['G_fsrq']:6.1f}" if ev['G_fsrq'] is not None else f"{'---':>6s}"
        gb = f"{ev['G_bll_obj']:6.1f}" if ev['G_bll_obj'] is not None else f"{'---':>6s}"
        wc = f"{ev['W_cls']:6.3f}" if ev['W_cls'] is not None else f"{'---':>6s}"
        fz = f"{sl['bll_hz_overall']:5.3f}" if 'bll_hz_overall' in sl else f"{'---':>5s}"
        print(f"{nm:21s} | {ev['G_all']:7.1f} {gc} {gf} {gb} {ev['W_all']:6.3f} {wc} | {fsr(sl.get('all_Lsyn_nu'))} {fsr(sl.get('all_Lgam_nu'))} {fsr(sl.get('fsrq_Lsyn_nu'))} {fsr(sl.get('bll_Lsyn_nu'))} {fsr(sl.get('bll_Lgam_nu'))} {fz}")

    # 5. 5-level MC convergence ladder (1e5 -> 2.5e5 -> 5e5 -> 1e6 -> 2e6)
    print("\n========================================================================")
    print("MC CONVERGENCE LADDER FOR M2_full_blob (N_sim = 1e5 .. 2e6)")
    print("========================================================================")
    conv_rows = []
    for n_c in [100000, 250000, 500000, 1000000, 2000000]:
        bf_c = make_base_draws(n_c, seed=7000 + n_c // 1000)
        bb_c = make_base_draws(n_c, seed=8000 + n_c // 1000)
        sf_c = forward_class_weighted(bf_c, True, params['M2_fsrq'])
        sb_c = forward_class_weighted(bb_c, False, params['M2_bll'])
        sc_c = combine_weighted(sf_c, sb_c, T['fsrq_frac'])
        ev_c = evaluate_weighted(sc_c, T, single_pop=False, do_w1=True)
        row = dict(N_sim=n_c, N_eff_f=ev_c['n_eff_f'], N_eff_b=ev_c['n_eff_b'],
                   G_all=ev_c['G_all'], G_cls=ev_c['G_cls'], G_fsrq=ev_c['G_fsrq'],
                   G_bll_obj=ev_c['G_bll_obj'], W_all=ev_c['W_all'],
                   all_Ls=ev_c['slopes']['all_Lsyn_nu'][0], all_Lg=ev_c['slopes']['all_Lgam_nu'][0],
                   fsrq_Ls=ev_c['slopes']['fsrq_Lsyn_nu'][0], bll_Ls=ev_c['slopes']['bll_Lsyn_nu'][0],
                   bll_Lg=ev_c['slopes']['bll_Lgam_nu'][0], bll_CD=ev_c['slopes']['bll_CD_nuobs'][0], f_z=ev_c['slopes']['bll_hz_overall'])
        conv_rows.append(row)
        print(f"  N={n_c:7d} (Neff_f={row['N_eff_f']:6.0f}, Neff_b={row['N_eff_b']:6.0f}): G_all={row['G_all']:6.1f}, G_cls={row['G_cls']:6.1f}, G_f={row['G_fsrq']:5.1f}, G_b={row['G_bll_obj']:5.1f} | all_Ls={row['all_Ls']:+.4f}, fsrq_Ls={row['fsrq_Ls']:+.4f}, bll_Ls={row['bll_Ls']:+.4f}, bll_Lg={row['bll_Lg']:+.4f}, bll_CD={row['bll_CD']:+.4f}, f_z={row['f_z']:.4f}")
        del bf_c, bb_c, sf_c, sb_c, sc_c
        _gc.collect()

    # 6. Unweighted brute-force rejection cross-check (N_raw = 5,000,000)
    print("\n========================================================================")
    print("UNWEIGHTED BRUTE-FORCE REJECTION-SAMPLING CROSS-CHECK (N_raw = 5,000,000)")
    print("========================================================================")
    uw = unweighted_crosscheck(params['M2_fsrq'], params['M2_bll'], n_raw=5000000, seed=4242)
    sl2 = evals['M2_full_blob']['slopes']
    print(f"  FSRQ: Weighted Ls~nu={sl2['fsrq_Lsyn_nu'][0]:+.4f}, Lg~nu={sl2['fsrq_Lgam_nu'][0]:+.4f}, CD~nu={sl2['fsrq_CD_nuobs'][0]:+.4f}")
    print(f"        Unweight Ls~nu={uw['FSRQ']['b_Ls_nu']:+.4f}, Lg~nu={uw['FSRQ']['b_Lg_nu']:+.4f}, CD~nu={uw['FSRQ']['b_CD_nu']:+.4f} (N_det={uw['FSRQ']['n_det']})")
    print(f"  BLL : Weighted Ls~nu={sl2['bll_Lsyn_nu'][0]:+.4f}, Lg~nu={sl2['bll_Lgam_nu'][0]:+.4f}, CD~nu={sl2['bll_CD_nuobs'][0]:+.4f}, f_z={sl2['bll_hz_overall']:.4f}")
    print(f"        Unweight Ls~nu={uw['BLL']['b_Ls_nu']:+.4f}, Lg~nu={uw['BLL']['b_Lg_nu']:+.4f}, CD~nu={uw['BLL']['b_CD_nu']:+.4f}, f_z={uw['BLL']['f_z']:.4f} (N_det={uw['BLL']['n_det']})")

    out = dict(
        params=params,
        opt_vals=opt_vals,
        multistart_diagnostics=ms_diag,
        evals=evals,
        evals_2M=evals_2M,
        convergence=conv_rows,
        unweighted_check=uw,
        profile_fsrq=profiles['profile_fsrq'],
        profile_bll=profiles['profile_bll'],
        closure=closure,
        runtime_sec=time.time() - t0
    )
    out_path = os.path.join(ROOT, 'part2_results.json')
    with open(out_path, 'w') as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
    print(f"\nTotal Part II runtime: {time.time() - t0:.1f} s. Saved {out_path}.", flush=True)

if __name__ == '__main__':
    main()
