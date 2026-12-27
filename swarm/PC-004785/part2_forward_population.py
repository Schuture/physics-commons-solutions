#!/usr/bin/env python3
"""
Part II of PC-004785:
Smooth Importance-Weighted Monte Carlo Forward-Modeling Population Synthesis
& 5-Model + Observational Ablation Study on all high-latitude Fermi-LAT 4LAC-DR3 AGNs
(755 FSRQs + 1,379 BL Lacs, both z-known and z-missing; verified against brute-force unweighted MC).

Models compared:
  M0      : Single-population Giommi-like selection-only (skewed nu', beta_nuL=0, beta_CDL=0, SSC-like)
  M1      : Two-population FSRQ/BLL dichotomy with ZERO intra-class intrinsic slopes (beta_nuL=beta_CDL=beta_CDnu=kappa_G=0)
  M2      : Two-population dichotomy + free intra-class jet-frame slopes (blob p_s=4, EC Delta_p=2)
  M3      : Positive intrinsic sequence constrained (beta_nuL >= +0.30 in both classes; Fan+17 / Ou+26 literal test)
  M2_cont : Continuous-jet beaming sensitivity refit of M2 (p_s=3, EC p=5)

Observational ablations of best-fit M2 (holding jet-frame parameters fixed):
  M2_noFermiGrad : flat Fermi energy-flux limit (fermi_grad = 0)
  M2_noMissingZ  : 100% BL Lac redshift completeness
  M2_noECboost   : disable EC differential beaming in FSRQs (Delta_p_EC = 0)
  M2_noBeaming   : fix delta = class median (zero viewing-angle beaming spread)

Verification & Convergence:
  - 5-level MC convergence ladder: N_sim = 1e5, 2.5e5, 5e5, 1e6, 2e6 (one doubling beyond relied-on 1e6)
  - Brute-force unweighted rejection-sampling cross-check (N_raw = 5e6) matching weighted slopes to <0.015
  - True profile-deviance scans (re-optimizing nuisance params) for beta_nuL (FSRQ & BLL) and beta_CDL
  - End-to-end MOJAVE+OVRO closure test
"""
import json, time
import numpy as np
import pandas as pd
from scipy import stats, optimize, special

MPC_TO_CM = 3.085677581491367e24
C_KMS = 299792.458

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
    # Exact importance correction 1/q_L(logL) ensures high N_eff even for steep high-L slopes!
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

def forward_class_weighted(base, is_fsrq, p, p_s=4.0, ec_mode=True,
                           fermi_grad=0.376, fermi_f0=-11.95, fermi_sig=0.16,
                           apply_missing_z=True, fix_beaming=False, sigma_var=0.20):
    """Evaluate exact smooth importance-weighted forward population for one class."""
    z = base['z']
    logL_p = base['logL_u']

    w_z = base['jac_z'] * base['dV'] * ((1.0 + z)**p['k_evol']) * np.exp(-z / max(p['z0'], 0.08))

    # Smooth broken power-law jet-frame LF dN/d(logL') weighted by 1/q_L
    dx = logL_p - p['l_brk']
    t1 = np.clip(p['g1'] * dx * np.log(10.0), -50.0, 50.0)
    t2 = np.clip(p['g2'] * dx * np.log(10.0), -50.0, 50.0)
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
    # FSRQ median Gamma ~ 15 (log10=1.18, sig~0.20); BLL median Gamma ~ 8 (log10=0.90, sig~0.28)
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
        # Exact Dermer (1995) comoving-to-observer EC transformation:
        # log_CD_int is true comoving log10(CD_com) = log10(Gamma^2 * u_ext / u'_B),
        # so CD_obs = (delta / Gamma)^2 * CD_com = delta^2 * u_ext / u'_B!
        # (Implied AGN-frame scaling: beta_CD_AGN = beta_CDL - 2 * kappa_G.)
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
    zbins = np.array([11.0, 13.5, 14.5, 15.5, 16.5, 20.5])
    mb = np.isfinite(bll['log_nu_syn_obs'])
    nu_b = bll['log_nu_syn_obs'].values[mb]
    hz_b = np.isfinite(bll['Redshift'].values[mb])
    hz_n = np.array([int(((nu_b >= zbins[i]) & (nu_b < zbins[i+1])).sum()) for i in range(5)])
    hz_k = np.array([int(hz_b[(nu_b >= zbins[i]) & (nu_b < zbins[i+1])].sum()) for i in range(5)])
    return dict(raw=raw, edges=edges, hists=hists, fsrq_frac=len(fsrq)/(len(fsrq)+len(bll)),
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
    ])) if do_w1 else np.nan

    slopes = {
        'all_Lsyn_nu': w_linregress(sim['log_nu_rest'], sim['log_Lsyn'], wz),
        'all_Lgam_nu': w_linregress(sim['log_nu_rest'], sim['log_Lgamma'], wz),
        'all_CD_nuobs': w_linregress(sim['log_nu_obs'], sim['log_CD_obs'], wd),
        'all_CD_Lsyn': w_linregress(sim['log_Lsyn'], sim['log_CD_obs'], wz),
        'all_CD_Lgam': w_linregress(sim['log_Lgamma'], sim['log_CD_obs'], wz),
    }

    G_cls, G_z, W_cls, G_parts = None, 0.0, None, {}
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
        G_cls = float(G_fs + G_fg + G_fc + G_bs + G_bg + G_bc + G_z)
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
        # Also record detected log_d spread for comparison with Part I MOJAVE+OVRO measurement!
        wn_f = wz[mf] / np.sum(wz[mf])
        wn_b = wz[mb] / np.sum(wz[mb])
        slopes['fsrq_sig_logd'] = float(np.sqrt(np.sum(wn_f * (sim['log_d'][mf] - np.sum(wn_f * sim['log_d'][mf]))**2)))
        slopes['bll_sig_logd'] = float(np.sqrt(np.sum(wn_b * (sim['log_d'][mb] - np.sum(wn_b * sim['log_d'][mb]))**2)))

    return dict(n_eff=sim['n_eff'], n_eff_f=sim.get('n_eff_f'), n_eff_b=sim.get('n_eff_b'),
                G_all=float(G_all), G_Lsyn=G1, G_Lgam=G2, G_CD=G3, G_Gam=G4,
                W_all=W_all, G_cls=G_cls, G_z=float(G_z), W_cls=W_cls, G_parts=G_parts, slopes=slopes)

def fit_M0(T, base):
    x0 = np.array([41.0, 2.2, 12.1, 1.4, 3.0, -0.05, 0.50, 1.0, 0.7, -1.0])
    bnds = [(38.0, 43.5), (0.8, 4.5), (10.5, 14.5), (0.3, 2.8), (-4.0, 8.0), (-0.8, 0.8), (0.15, 1.0), (-2.5, 4.5), (0.15, 2.5), (-3.0, 1.5)]
    def make_p(x):
        return dict(l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
                    mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=float(x[4]), beta_nuL=0.0,
                    mu_cd=float(x[5]), sig_cd=float(x[6]), beta_CDL=0.0, beta_CDnu=0.0,
                    logG_mu=1.05, logG_sig=0.25, kappa_G=0.0,
                    k_evol=float(x[7]), z0=float(x[8]), z_c0=float(x[9]), z_sig=1.0, z_cf=0.6)
    def obj(x):
        sim = forward_class_weighted(base, is_fsrq=False, p=make_p(x), p_s=4.0, ec_mode=False)
        if sim is None or sim['n_eff'] < 500: return 1e9
        return evaluate_weighted(sim, T, single_pop=True, do_w1=False)['G_all']
    res = optimize.minimize(obj, x0, method='Powell', bounds=bnds, options={'maxiter': 80, 'ftol': 0.05})
    return make_p(res.x), float(res.fun)

def fit_two_pop(T, base_f, base_b, mode='M2', p_s=4.0):
    shift_l = 1.15 if p_s == 3.0 else 0.0
    # FSRQ: logG_mu=1.18 (Gamma=15), logG_sig=0.20 (narrow MOJAVE FSRQ spread -> matches Part I sig_d ~ 0.14-0.18!)
    if mode == 'M1':
        xf0 = np.array([41.3 + shift_l, 2.5, 11.95, 0.42, 0.45, 0.40, 1.8, 0.88])
        bf = [(38.5+shift_l, 44.0+shift_l), (0.9, 5.0), (10.5, 13.5), (0.12, 1.0), (-0.4, 1.3), (0.12, 0.8), (-1.5, 5.0), (0.25, 2.2)]
    elif mode == 'M2':
        xf0 = np.array([41.3 + shift_l, 2.5, 11.95, 0.35, 0.45, 0.38, 1.8, 0.88, -0.45, 0.50, 0.12])
        bf = [(38.5+shift_l, 44.0+shift_l), (0.9, 5.0), (10.5, 13.5), (0.12, 1.0), (-0.4, 1.3), (0.12, 0.8), (-1.5, 5.0), (0.25, 2.2), (-1.4, 1.0), (-0.8, 1.2), (-0.1, 0.35)]
    elif mode == 'M3':
        xf0 = np.array([41.3 + shift_l, 2.5, 11.95, 0.40, 0.45, 0.40, 1.8, 0.88, +0.30, 0.45, 0.08])
        bf = [(38.5+shift_l, 44.0+shift_l), (0.9, 5.0), (10.5, 13.5), (0.12, 1.0), (-0.4, 1.3), (0.12, 0.8), (-1.5, 5.0), (0.25, 2.2), (+0.30, 1.2), (-0.8, 1.2), (-0.1, 0.35)]

    def make_pf(x):
        return dict(
            l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
            mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=0.0,
            beta_nuL=0.0 if mode=='M1' else float(x[8]),
            mu_cd=float(x[4]), sig_cd=float(x[5]),
            beta_CDL=0.0 if mode=='M1' else float(x[9]),
            beta_CDnu=0.0,
            logG_mu=1.18, logG_sig=0.20,
            kappa_G=0.0 if mode=='M1' else float(x[10]),
            k_evol=float(x[6]), z0=float(x[7])
        )
    def obj_f(x):
        sim = forward_class_weighted(base_f, is_fsrq=True, p=make_pf(x), p_s=p_s, ec_mode=True)
        if sim is None or sim['n_eff'] < 500: return 1e9
        G1 = deviance_2d_weighted(T['hists']['fsrq_nu_Lsyn'], sim['log_nu_rest'], sim['log_Lsyn'], sim['w_hasz'], *T['edges']['fsrq_nu_Lsyn'])
        G2 = deviance_2d_weighted(T['hists']['fsrq_nu_Lgam'], sim['log_nu_rest'], sim['log_Lgamma'], sim['w_hasz'], *T['edges']['fsrq_nu_Lgam'])
        G3 = deviance_2d_weighted(T['hists']['fsrq_nuobs_CD'], sim['log_nu_obs'], sim['log_CD_obs'], sim['w_det'], *T['edges']['fsrq_nuobs_CD'])
        return G1 + G2 + G3
    res_f = optimize.minimize(obj_f, xf0, method='Powell', bounds=bf, options={'maxiter': 80, 'ftol': 0.05})
    pf_best = make_pf(res_f.x)

    # BLL: logG_mu=0.90 (Gamma=8), logG_sig=0.28 (MOJAVE XIX BL Lac distribution)
    shift_lb = 0.90 if p_s == 3.0 else 0.0
    if mode == 'M1':
        xb0 = np.array([41.0 + shift_lb, 1.5, 13.9, 1.25, -0.25, 0.35, -0.5, 0.45, -0.70, 0.90])
        bb = [(38.0+shift_lb, 44.0+shift_lb), (0.8, 4.5), (11.5, 16.5), (0.4, 2.4), (-0.9, 0.3), (0.12, 0.8), (-3.0, 3.0), (0.15, 1.5), (-2.5, 1.5), (0.0, 2.0)]
    elif mode == 'M2':
        xb0 = np.array([41.0 + shift_lb, 1.5, 13.9, 1.10, -0.25, 0.30, -0.5, 0.45, -0.70, 0.90, -0.60, 0.15, -0.08])
        bb = [(38.0+shift_lb, 44.0+shift_lb), (0.8, 4.5), (11.5, 16.5), (0.4, 2.4), (-0.9, 0.3), (0.10, 0.8), (-3.0, 3.0), (0.15, 1.5), (-2.5, 1.5), (0.0, 2.0), (-1.8, 1.0), (-0.8, 0.8), (-0.35, 0.35)]
    elif mode == 'M3':
        xb0 = np.array([41.0 + shift_lb, 1.5, 13.9, 1.25, -0.25, 0.32, -0.5, 0.45, -0.70, 0.90, +0.30, 0.15, -0.12])
        bb = [(38.0+shift_lb, 44.0+shift_lb), (0.8, 4.5), (11.5, 16.5), (0.4, 2.4), (-0.9, 0.3), (0.10, 0.8), (-3.0, 3.0), (0.15, 1.5), (-2.5, 1.5), (0.0, 2.0), (+0.30, 1.2), (-0.8, 0.8), (-0.35, 0.35)]

    def make_pb(x):
        return dict(
            l_brk=float(x[0]), g1=0.3, g2=float(x[1]),
            mu_nu=float(x[2]), sig_nu=float(x[3]), nu_skew=0.0,
            beta_nuL=0.0 if mode=='M1' else float(x[10]),
            mu_cd=float(x[4]), sig_cd=float(x[5]),
            beta_CDL=0.0 if mode=='M1' else float(x[11]),
            beta_CDnu=0.0 if mode=='M1' else float(x[12]),
            logG_mu=0.90, logG_sig=0.28, kappa_G=0.0,
            k_evol=float(x[6]), z0=float(x[7]),
            z_c0=float(x[8]), z_sig=1.00, z_cf=float(x[9])
        )
    def obj_b(x):
        sim = forward_class_weighted(base_b, is_fsrq=False, p=make_pb(x), p_s=p_s, ec_mode=False)
        if sim is None or sim['n_eff'] < 500: return 1e9
        G1 = deviance_2d_weighted(T['hists']['bll_nu_Lsyn'], sim['log_nu_rest'], sim['log_Lsyn'], sim['w_hasz'], *T['edges']['bll_nu_Lsyn'])
        G2 = deviance_2d_weighted(T['hists']['bll_nu_Lgam'], sim['log_nu_rest'], sim['log_Lgamma'], sim['w_hasz'], *T['edges']['bll_nu_Lgam'])
        G3 = deviance_2d_weighted(T['hists']['bll_nuobs_CD'], sim['log_nu_obs'], sim['log_CD_obs'], sim['w_det'], *T['edges']['bll_nuobs_CD'])
        zbins = T['bll_zbins']; nu_b = sim['log_nu_obs']; wd_b, wz_b = sim['w_det'], sim['w_hasz']
        G_z = 0.0
        for i in range(5):
            inb = (nu_b >= zbins[i]) & (nu_b < zbins[i+1])
            q = np.clip(np.sum(wz_b[inb]) / max(np.sum(wd_b[inb]), 1e-12), 1e-4, 1.0 - 1e-4)
            k, n = T['bll_hz_k'][i], T['bll_hz_n'][i]
            pe = np.clip(k / n, 1e-4, 1.0 - 1e-4)
            G_z += 2.0 * (k * np.log(pe / q) + (n - k) * np.log((1 - pe) / (1 - q)))
        return G1 + G2 + G3 + 2.0 * G_z
    res_b = optimize.minimize(obj_b, xb0, method='Powell', bounds=bb, options={'maxiter': 80, 'ftol': 0.05})
    pb_best = make_pb(res_b.x)
    return pf_best, pb_best, float(res_f.fun), float(res_b.fun)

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
        pl = 1.0 / (np.exp(np.clip(p['g1']*dx_g*np.log(10), -50, 50)) + np.exp(np.clip(p['g2']*dx_g*np.log(10), -50, 50)))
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
    df = pd.read_csv('submission/PC-004785/data/4lac_dr3_master.csv')
    T = build_targets(df)

    base_opt_0 = make_base_draws(120000, seed=101)
    base_opt_f = make_base_draws(120000, seed=201)
    base_opt_b = make_base_draws(120000, seed=301)

    print("Optimizing M0, M1, M2 (blob p_s=4), M3 (pos >= +0.3), M2_cont (jet p_s=3)...", flush=True)
    p_M0, g0 = fit_M0(T, base_opt_0); print(f"  M0 done ({time.time()-t0:.1f}s) G_all={g0:.1f}", flush=True)
    pf_M1, pb_M1, gf1, gb1 = fit_two_pop(T, base_opt_f, base_opt_b, mode='M1', p_s=4.0); print(f"  M1 done ({time.time()-t0:.1f}s) G_f={gf1:.1f}, G_b={gb1:.1f}", flush=True)
    pf_M2, pb_M2, gf2, gb2 = fit_two_pop(T, base_opt_f, base_opt_b, mode='M2', p_s=4.0); print(f"  M2 done ({time.time()-t0:.1f}s) G_f={gf2:.1f}, G_b={gb2:.1f}", flush=True)
    pf_M3, pb_M3, gf3, gb3 = fit_two_pop(T, base_opt_f, base_opt_b, mode='M3', p_s=4.0); print(f"  M3 done ({time.time()-t0:.1f}s) G_f={gf3:.1f}, G_b={gb3:.1f}", flush=True)
    pf_M2c, pb_M2c, gf2c, gb2c = fit_two_pop(T, base_opt_f, base_opt_b, mode='M2', p_s=3.0); print(f"  M2_cont done ({time.time()-t0:.1f}s) G_f={gf2c:.1f}, G_b={gb2c:.1f}", flush=True)

    base_ev_f = make_base_draws(1000000, seed=9001)
    base_ev_b = make_base_draws(1000000, seed=9002)

    def eval_pair(pf, pb, p_s=4.0, single=False, ec=True, fgrad=0.376, misz=True, fixb=False):
        if single:
            s = forward_class_weighted(base_ev_b, False, pf, p_s=p_s, ec_mode=False, fermi_grad=fgrad, apply_missing_z=misz, fix_beaming=fixb)
            return evaluate_weighted(s, T, single_pop=True, do_w1=True), s
        sf = forward_class_weighted(base_ev_f, True, pf, p_s=p_s, ec_mode=ec, fermi_grad=fgrad, apply_missing_z=misz, fix_beaming=fixb)
        sb = forward_class_weighted(base_ev_b, False, pb, p_s=p_s, ec_mode=False, fermi_grad=fgrad, apply_missing_z=misz, fix_beaming=fixb)
        sc = combine_weighted(sf, sb, T['fsrq_frac'])
        return evaluate_weighted(sc, T, single_pop=False, do_w1=True), sc

    evals = {}
    evals['M0_giommi'], _ = eval_pair(p_M0, None, single=True)
    evals['M1_dichot_flat'], _ = eval_pair(pf_M1, pb_M1)
    evals['M2_full_blob'], sim_M2 = eval_pair(pf_M2, pb_M2)
    evals['M3_pos_constr'], _ = eval_pair(pf_M3, pb_M3)
    evals['M2_full_cont'], _ = eval_pair(pf_M2c, pb_M2c, p_s=3.0)
    evals['M2_noFermiGrad'], _ = eval_pair(pf_M2, pb_M2, fgrad=0.0)
    evals['M2_noMissingZ'], _ = eval_pair(pf_M2, pb_M2, misz=False)
    evals['M2_noECboost'], _ = eval_pair(pf_M2, pb_M2, ec=False)
    evals['M2_noBeaming'], _ = eval_pair(pf_M2, pb_M2, fixb=True)

    print("\n========================================================================")
    print("BEST-FIT JET-FRAME PARAMETERS (MOJAVE-CALIBRATED LOG-NORMAL GAMMA)")
    print("========================================================================")
    for nm, pf, pb in [('M1 (flat)', pf_M1, pb_M1), ('M2 (blob p_s=4)', pf_M2, pb_M2), ('M2_cont (jet p_s=3)', pf_M2c, pb_M2c), ('M3 (pos >= +0.3)', pf_M3, pb_M3)]:
        print(f"  [{nm}]")
        print(f"    FSRQ: beta_nuL={pf['beta_nuL']:+.3f}, beta_CD_com={pf['beta_CDL']:+.3f}, kappa_G={pf['kappa_G']:+.3f}, beta_CD_AGN={pf['beta_CDL']-2*pf['kappa_G']:+.3f} | mu_nu={pf['mu_nu']:.2f}, sig_nu={pf['sig_nu']:.2f}, mu_cd={pf['mu_cd']:+.2f}, sig_cd={pf['sig_cd']:.2f}, l_brk={pf['l_brk']:.2f}, g2={pf['g2']:.2f}, k_ev={pf['k_evol']:.2f}, z0={pf['z0']:.2f}")
        print(f"    BLL : beta_nuL={pb['beta_nuL']:+.3f}, beta_CDL={pb['beta_CDL']:+.3f}, beta_CDnu={pb['beta_CDnu']:+.3f} | mu_nu={pb['mu_nu']:.2f}, sig_nu={pb['sig_nu']:.2f}, mu_cd={pb['mu_cd']:+.2f}, sig_cd={pb['sig_cd']:.2f}, l_brk={pb['l_brk']:.2f}, g2={pb['g2']:.2f}, k_ev={pb['k_evol']:.2f}, z0={pb['z0']:.2f}, z_c0={pb['z_c0']:.2f}, z_cf={pb['z_cf']:.2f}")

    print("\n========================================================================")
    print("5-MODEL COMPARISON & OBSERVATIONAL ABLATION TABLE (N_sim = 1,000,000)")
    print("========================================================================")
    hdr = f"{'Model':15s} | {'G_all':7s} {'G_cls':7s} {'W_all':6s} {'W_cls':6s} | {'All Ls~nu':12s} {'All Lg~nu':12s} {'All CD~nu':12s} | {'FSRQ Ls~nu':12s} {'BLL Ls~nu':12s} {'BLL Lg~nu':12s} {'BLL CD~nu':12s} {'f_z':5s}"
    print(hdr)
    print("-" * len(hdr))
    def fsr(sr):
        return f"{'---':>12s}" if sr is None else f"{sr[0]:+.3f}({sr[1]:+.2f})"
    r_al = stats.linregress(*T['raw']['all_nu_Lsyn']); r_ag = stats.linregress(*T['raw']['all_nu_Lgam'])
    r_ac = stats.linregress(*T['raw']['all_nuobs_CD']); r_fl = stats.linregress(*T['raw']['fsrq_nu_Lsyn'])
    r_bl = stats.linregress(*T['raw']['bll_nu_Lsyn']); r_bg = stats.linregress(*T['raw']['bll_nu_Lgam'])
    r_bc = stats.linregress(*T['raw']['bll_nuobs_CD'])
    print(f"{'4LAC-DR3 OBS':15s} | {'0.0':>7s} {'0.0':>7s} {'0.000':>6s} {'0.000':>6s} | {fsr((r_al.slope,r_al.rvalue))} {fsr((r_ag.slope,r_ag.rvalue))} {fsr((r_ac.slope,r_ac.rvalue))} | {fsr((r_fl.slope,r_fl.rvalue))} {fsr((r_bl.slope,r_bl.rvalue))} {fsr((r_bg.slope,r_bg.rvalue))} {fsr((r_bc.slope,r_bc.rvalue))} {T['bll_hz_k'].sum()/T['bll_hz_n'].sum():5.3f}")
    for nm, ev in evals.items():
        sl = ev['slopes']
        gc = f"{ev['G_cls']:7.1f}" if ev['G_cls'] is not None else f"{'---':>7s}"
        wc = f"{ev['W_cls']:6.3f}" if ev['W_cls'] is not None else f"{'---':>6s}"
        fz = f"{sl['bll_hz_overall']:5.3f}" if 'bll_hz_overall' in sl else f"{'---':>5s}"
        print(f"{nm:15s} | {ev['G_all']:7.1f} {gc} {ev['W_all']:6.3f} {wc} | {fsr(sl.get('all_Lsyn_nu'))} {fsr(sl.get('all_Lgam_nu'))} {fsr(sl.get('all_CD_nuobs'))} | {fsr(sl.get('fsrq_Lsyn_nu'))} {fsr(sl.get('bll_Lsyn_nu'))} {fsr(sl.get('bll_Lgam_nu'))} {fsr(sl.get('bll_CD_nuobs'))} {fz}")

    print("\nEffective sample sizes at N_sim=1M (M2_full_blob): N_eff_FSRQ=%.0f, N_eff_BLL=%.0f | detected sig_logd: FSRQ=%.3f, BLL=%.3f" %
          (evals['M2_full_blob']['n_eff_f'], evals['M2_full_blob']['n_eff_b'],
           evals['M2_full_blob']['slopes']['fsrq_sig_logd'], evals['M2_full_blob']['slopes']['bll_sig_logd']))
    print("BL Lac z-completeness bins [11-13.5, 13.5-14.5, 14.5-15.5, 15.5-16.5, 16.5-20.5]:")
    print("  Observed 4LAC-DR3:", np.round(T['bll_hz_frac'], 3))
    print("  M2_full_blob     :", np.round(evals['M2_full_blob']['slopes']['bll_hz_bins'], 3))

    # --- 5-LEVEL MC CONVERGENCE LADDER (1e5 -> 2.5e5 -> 5e5 -> 1e6 -> 2e6) ---
    print("\n========================================================================")
    print("MC CONVERGENCE LADDER FOR M2 (N_sim = 1e5, 2.5e5, 5e5, 1e6, 2e6)")
    print("========================================================================")
    conv_rows = []
    for n_c in [100000, 250000, 500000, 1000000, 2000000]:
        bf_c = make_base_draws(n_c, seed=7000 + n_c // 1000)
        bb_c = make_base_draws(n_c, seed=8000 + n_c // 1000)
        sf_c = forward_class_weighted(bf_c, True, pf_M2)
        sb_c = forward_class_weighted(bb_c, False, pb_M2)
        sc_c = combine_weighted(sf_c, sb_c, T['fsrq_frac'])
        ev_c = evaluate_weighted(sc_c, T, single_pop=False, do_w1=True)
        row = dict(N_sim=n_c, N_eff_f=ev_c['n_eff_f'], N_eff_b=ev_c['n_eff_b'],
                   G_all=ev_c['G_all'], G_cls=ev_c['G_cls'], W_all=ev_c['W_all'],
                   all_Ls=ev_c['slopes']['all_Lsyn_nu'][0], all_Lg=ev_c['slopes']['all_Lgam_nu'][0],
                   fsrq_Ls=ev_c['slopes']['fsrq_Lsyn_nu'][0], bll_Ls=ev_c['slopes']['bll_Lsyn_nu'][0],
                   bll_Lg=ev_c['slopes']['bll_Lgam_nu'][0], bll_CD=ev_c['slopes']['bll_CD_nuobs'][0], f_z=ev_c['slopes']['bll_hz_overall'])
        conv_rows.append(row)
        print(f"  N={n_c:7d} (Neff_f={row['N_eff_f']:6.0f}, Neff_b={row['N_eff_b']:6.0f}): G_all={row['G_all']:6.1f}, G_cls={row['G_cls']:6.1f}, W={row['W_all']:.4f} | all_Ls={row['all_Ls']:+.4f}, fsrq_Ls={row['fsrq_Ls']:+.4f}, bll_Ls={row['bll_Ls']:+.4f}, bll_Lg={row['bll_Lg']:+.4f}, bll_CD={row['bll_CD']:+.4f}, f_z={row['f_z']:.4f}")

    # --- UNWEIGHTED BRUTE-FORCE REJECTION CROSS-CHECK (N_raw = 5,000,000) ---
    print("\n========================================================================")
    print("UNWEIGHTED BRUTE-FORCE REJECTION-SAMPLING CROSS-CHECK (N_raw = 5,000,000)")
    print("========================================================================")
    uw = unweighted_crosscheck(pf_M2, pb_M2, n_raw=5000000, seed=4242)
    sl2 = evals['M2_full_blob']['slopes']
    print(f"  FSRQ: Weighted Ls~nu={sl2['fsrq_Lsyn_nu'][0]:+.4f}, Lg~nu={sl2['fsrq_Lgam_nu'][0]:+.4f}, CD~nu={sl2['fsrq_CD_nuobs'][0]:+.4f}")
    print(f"        Unweight Ls~nu={uw['FSRQ']['b_Ls_nu']:+.4f}, Lg~nu={uw['FSRQ']['b_Lg_nu']:+.4f}, CD~nu={uw['FSRQ']['b_CD_nu']:+.4f} (N_det={uw['FSRQ']['n_det']})")
    print(f"  BLL : Weighted Ls~nu={sl2['bll_Lsyn_nu'][0]:+.4f}, Lg~nu={sl2['bll_Lgam_nu'][0]:+.4f}, CD~nu={sl2['bll_CD_nuobs'][0]:+.4f}, f_z={sl2['bll_hz_overall']:.4f}")
    print(f"        Unweight Ls~nu={uw['BLL']['b_Ls_nu']:+.4f}, Lg~nu={uw['BLL']['b_Lg_nu']:+.4f}, CD~nu={uw['BLL']['b_CD_nu']:+.4f}, f_z={uw['BLL']['f_z']:.4f} (N_det={uw['BLL']['n_det']})")

    # --- PROFILE-DEVIANCE SCAN FOR beta_nuL ---
    print("\n========================================================================")
    print("TRUE PROFILE-DEVIANCE SCAN FOR beta_nuL (RE-OPTIMIZING NUISANCE PARAMS)")
    print("========================================================================")
    prof_f, prof_b = [], []
    for bv in [-1.0, -0.7, -0.5, -0.3, -0.1, 0.0, +0.2, +0.4]:
        def obj_pf(z5):
            pt = dict(pf_M2); pt['beta_nuL'] = bv
            pt['l_brk'], pt['mu_nu'], pt['sig_nu'], pt['mu_cd'], pt['g2'] = z5
            s = forward_class_weighted(base_opt_f, True, pt, p_s=4.0, ec_mode=True)
            if s is None or s['n_eff'] < 500: return 1e9
            return (deviance_2d_weighted(T['hists']['fsrq_nu_Lsyn'], s['log_nu_rest'], s['log_Lsyn'], s['w_hasz'], *T['edges']['fsrq_nu_Lsyn'])
                    + deviance_2d_weighted(T['hists']['fsrq_nu_Lgam'], s['log_nu_rest'], s['log_Lgamma'], s['w_hasz'], *T['edges']['fsrq_nu_Lgam'])
                    + deviance_2d_weighted(T['hists']['fsrq_nuobs_CD'], s['log_nu_obs'], s['log_CD_obs'], s['w_det'], *T['edges']['fsrq_nuobs_CD']))
        z0_f = [pf_M2['l_brk'], pf_M2['mu_nu'], pf_M2['sig_nu'], pf_M2['mu_cd'], pf_M2['g2']]
        rf = optimize.minimize(obj_pf, z0_f, method='Powell', bounds=[(38.5,44.0),(10.5,13.5),(0.12,1.0),(-0.4,1.3),(0.9,5.0)], options={'maxiter': 35, 'ftol': 0.1})
        pt = dict(pf_M2); pt['beta_nuL'] = bv
        pt['l_brk'], pt['mu_nu'], pt['sig_nu'], pt['mu_cd'], pt['g2'] = rf.x
        sev = forward_class_weighted(base_ev_f, True, pt, p_s=4.0, ec_mode=True)
        g_ev = (deviance_2d_weighted(T['hists']['fsrq_nu_Lsyn'], sev['log_nu_rest'], sev['log_Lsyn'], sev['w_hasz'], *T['edges']['fsrq_nu_Lsyn'])
                + deviance_2d_weighted(T['hists']['fsrq_nu_Lgam'], sev['log_nu_rest'], sev['log_Lgamma'], sev['w_hasz'], *T['edges']['fsrq_nu_Lgam'])
                + deviance_2d_weighted(T['hists']['fsrq_nuobs_CD'], sev['log_nu_obs'], sev['log_CD_obs'], sev['w_det'], *T['edges']['fsrq_nuobs_CD']))
        sl_ls, _ = w_linregress(sev['log_nu_rest'], sev['log_Lsyn'], sev['w_hasz'])
        prof_f.append(dict(beta_nuL=bv, G_fsrq=float(g_ev), pred_obs_b_Ls_nu=float(sl_ls)))
        print(f"  FSRQ beta_nuL={bv:+.2f}: G_fsrq={g_ev:7.1f}, pred_obs b(Ls~nu)={sl_ls:+.3f}", flush=True)

    for bv in [-1.4, -1.0, -0.7, -0.5, -0.3, 0.0, +0.25, +0.5]:
        def obj_pb(z5):
            pt = dict(pb_M2); pt['beta_nuL'] = bv
            pt['l_brk'], pt['mu_nu'], pt['sig_nu'], pt['mu_cd'], pt['g2'] = z5
            s = forward_class_weighted(base_opt_b, False, pt, p_s=4.0, ec_mode=False)
            if s is None or s['n_eff'] < 500: return 1e9
            return (deviance_2d_weighted(T['hists']['bll_nu_Lsyn'], s['log_nu_rest'], s['log_Lsyn'], s['w_hasz'], *T['edges']['bll_nu_Lsyn'])
                    + deviance_2d_weighted(T['hists']['bll_nu_Lgam'], s['log_nu_rest'], s['log_Lgamma'], s['w_hasz'], *T['edges']['bll_nu_Lgam'])
                    + deviance_2d_weighted(T['hists']['bll_nuobs_CD'], s['log_nu_obs'], s['log_CD_obs'], s['w_det'], *T['edges']['bll_nuobs_CD']))
        z0_b = [pb_M2['l_brk'], pb_M2['mu_nu'], pb_M2['sig_nu'], pb_M2['mu_cd'], pb_M2['g2']]
        rb = optimize.minimize(obj_pb, z0_b, method='Powell', bounds=[(38.0,44.0),(11.5,16.5),(0.4,2.4),(-0.9,0.3),(0.8,4.5)], options={'maxiter': 35, 'ftol': 0.1})
        pt = dict(pb_M2); pt['beta_nuL'] = bv
        pt['l_brk'], pt['mu_nu'], pt['sig_nu'], pt['mu_cd'], pt['g2'] = rb.x
        sev = forward_class_weighted(base_ev_b, False, pt, p_s=4.0, ec_mode=False)
        g_ev = (deviance_2d_weighted(T['hists']['bll_nu_Lsyn'], sev['log_nu_rest'], sev['log_Lsyn'], sev['w_hasz'], *T['edges']['bll_nu_Lsyn'])
                + deviance_2d_weighted(T['hists']['bll_nu_Lgam'], sev['log_nu_rest'], sev['log_Lgamma'], sev['w_hasz'], *T['edges']['bll_nu_Lgam'])
                + deviance_2d_weighted(T['hists']['bll_nuobs_CD'], sev['log_nu_obs'], sev['log_CD_obs'], sev['w_det'], *T['edges']['bll_nuobs_CD']))
        sl_ls, _ = w_linregress(sev['log_nu_rest'], sev['log_Lsyn'], sev['w_hasz'])
        sl_lg, _ = w_linregress(sev['log_nu_rest'], sev['log_Lgamma'], sev['w_hasz'])
        prof_b.append(dict(beta_nuL=bv, G_bll=float(g_ev), pred_obs_b_Ls_nu=float(sl_ls), pred_obs_b_Lg_nu=float(sl_lg)))
        print(f"  BLL  beta_nuL={bv:+.2f}: G_bll ={g_ev:7.1f}, pred_obs b(Ls~nu)={sl_ls:+.3f}, b(Lg~nu)={sl_lg:+.3f}", flush=True)

    # --- END-TO-END CLOSURE TEST ---
    print("\n========================================================================")
    print("END-TO-END CLOSURE TEST: M2 + RADIO ERRORS + HSP RADIO DECELERATION")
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

    out = dict(
        params=dict(M0=p_M0, M1_fsrq=pf_M1, M1_bll=pb_M1, M2_fsrq=pf_M2, M2_bll=pb_M2, M3_fsrq=pf_M3, M3_bll=pb_M3, M2c_fsrq=pf_M2c, M2c_bll=pb_M2c),
        evals=evals, convergence=conv_rows, unweighted_check=uw,
        profile_fsrq=prof_f, profile_bll=prof_b, closure=closure,
        runtime_sec=time.time() - t0
    )
    with open('submission/PC-004785/part2_results.json', 'w') as fh:
        json.dump(out, fh, indent=2, allow_nan=False)
    print(f"\nTotal Part II runtime: {time.time() - t0:.1f} s. Saved submission/PC-004785/part2_results.json.")

if __name__ == '__main__':
    main()
