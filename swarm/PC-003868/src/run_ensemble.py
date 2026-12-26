#!/usr/bin/env python3
"""Master probabilistic overshoot ensemble for the Greenland Ice Sheet (PC-003868).

Computes uncertainty-propagated (P, D) safe-overshoot boundaries across stabilisation levels
T_stab in {0.5, 1.0, 1.25, 1.5} C (relative to T_target = 1.5 C above pre-industrial) using a
24-structure multi-physics 1D axisymmetric GrIS PDE ensemble:
  - 3 SMB physics: dEBM-simple (Krebs-Kanzow/Bochow 2023), PDD (EISMINT), EBM-coupled (REMBO-like)
  - 2 ice dynamics: pure SIA (Glen n=3), SIA + regularized-Coulomb basal sliding
  - 2 bedrock morphologies: RIM (intermediate-state capable), FLAT (sharp binary bistable)
  - 2 GIA physics: Lingle-Clark viscoelastic flexural half-space (Hankel), ELRA local relaxation

Propagates 4 distinct uncertainty sources:
  1. Climate/threshold-inducing parameters (CMIP6 a_JJA, ratio_w_s, gamma_p; lapse rate;
     bare-ice albedo / DDF_ice; residual SMB offset c2/T_shift)
  2. Response-timescale-inducing parameters (E_SIA, till friction multiplier, mantle viscosity / tau_GIA)
  3. Model structural spread (uniform over the 24 distinct physical model structures)
  4. Internal climate variability (CMIP6 piControl annual AR(1) Greenland JJA noise + red-noise check)

Also computes:
  - Exact calibration & emergent equilibrium (T_crit, tau_loss) distribution + No-GIA ablation
  - Direct comparison to fold inverse-square law baseline (Ritchie 2026 Overshoots_review code +
    re-calibrated fold law using our ensemble's own emergent (T_crit, tau) distribution!)
  - Four-way variance decomposition (law of total variance / conditional fixing)
  - Trajectory-shape sensitivity (parabolic, cosine, flat-top, asymmetric slow-cooling)
  - Red-noise / multidecadal persistence sensitivity (CMIP6 10-yr/20-yr ratio)
  - Comparison to Willeit et al. (2026) EarthArXiv SLR_10kyr vs peak warming
  - Full convergence table: nr in {41, 61, 81, 161}, dt in {40, 20, 10, 5} yr,
    t_end in {20, 40, 60, 100} kyr, N_MC in {144, 288, 576, 1152} (nominal: nr=41, dt=20 yr, t_end=40 kyr, N_MC=144)
"""
import json
import math
import os
import sys
import time
import numpy as np
from numba import njit
from scipy.stats import exponnorm, truncnorm
from scipy.optimize import least_squares

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gris_pde as gp

# Fixed RNG seed for full reproducibility
SEED = 20261225

# Base T_cal per (smb_type, bed_type) calibrated at GMT_PI = 0.5 C (1980-2000 ref)
# so present-day equilibrium V0 ~ 6.8-7.6 m SLE and emergent thresholds span Bochow 2023 (1.0-2.2 C)
# and Willeit 2026 (~1.9 C dT_JJA).
TCAL_BASE = {
    (0, 0): 2.55,   # dEBM-simple, RIM  -> GMT_crit_025 ~ 2.18-2.35 C (Bochow PISM-dEBM)
    (0, 1): 0.85,   # dEBM-simple, FLAT -> GMT_crit_025 ~ 1.68 C (Bochow Yelmo-REMBO)
    (1, 0): 3.60,   # PDD, RIM          -> GMT_crit_025 ~ 2.52 C
    (1, 1): 2.00,   # PDD, FLAT         -> GMT_crit_025 ~ 1.68 C
    (2, 0): -1.05,  # EBM-coupled, RIM  -> GMT_crit_025 ~ 1.85-2.01 C
    (2, 1): -3.05,  # EBM-coupled, FLAT -> GMT_crit_025 ~ 1.55-1.70 C
}

SMB_NAMES = ['dEBM-simple', 'PDD', 'EBM-coupled']
DYN_NAMES = ['SIA', 'SIA+Coulomb']
BED_NAMES = ['RIM', 'FLAT']
GIA_NAMES = ['Lingle-Clark', 'ELRA']


def load_cmip6_calibration():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'cmip6_calibration.json')
    if os.path.exists(path):
        with open(path) as f:
            cal = json.load(f)
        pi = cal.get('piControl', {})
        ssp = cal.get('ssp585', {})
        sigs = [v['grl_jja']['sigma'] for v in pi.values()]
        phis = [max(0.0, v['grl_jja']['ar1_phi']) for v in pi.values()]
        r10s = [v['grl_jja']['ratio_10yr_vs_ar1'] for v in pi.values() if np.isfinite(v['grl_jja']['ratio_10yr_vs_ar1'])]
        r20s = [v['grl_jja']['ratio_20yr_vs_ar1'] for v in pi.values() if np.isfinite(v['grl_jja']['ratio_20yr_vs_ar1'])]
        a_jjas = [v['a_jja'] for v in ssp.values()]
        w_s = [v['djf_to_jja'] for v in ssp.values()]
        gps = [v['gamma_p_pct_per_K_jja'] / 100.0 for v in ssp.values() if 'gamma_p_pct_per_K_jja' in v]
        return {
            'source': 'cmip6_calibration.json',
            'n_picontrol_models': len(sigs),
            'sigma_jja': float(np.mean(sigs)),
            'sigma_jja_range': [float(np.min(sigs)), float(np.max(sigs))],
            'phi1_ar1': float(np.mean(phis)),
            'phi1_range': [float(np.min(phis)), float(np.max(phis))],
            'ratio_10yr_mean': float(np.mean(r10s)) if r10s else 1.0,
            'ratio_20yr_mean': float(np.mean(r20s)) if r20s else 1.0,
            'ssp_a_jja_mean': float(np.mean(a_jjas)) if a_jjas else 1.19,
            'ssp_a_jja_std': float(np.std(a_jjas, ddof=1)) if len(a_jjas) > 1 else 0.15,
            'ssp_w_s_mean': float(np.mean(w_s)) if w_s else 1.61,
            'ssp_gamma_p_mean': float(np.mean(gps)) if gps else 0.036,
            'ssp_gamma_p_std': float(np.std(gps, ddof=1)) if len(gps) > 1 else 0.012,
        }
    return {
        'source': 'fallback',
        'n_picontrol_models': 0,
        'sigma_jja': 0.55,
        'phi1_ar1': 0.10,
        'ratio_10yr_mean': 1.15,
        'ratio_20yr_mean': 1.15,
        'ssp_a_jja_mean': 1.19,
        'ssp_a_jja_std': 0.15,
        'ssp_w_s_mean': 1.61,
        'ssp_gamma_p_mean': 0.036,
        'ssp_gamma_p_std': 0.012,
    }


def make_overshoot_series(P, D, T_stab, dt_yr=10.0, t_end=50000.0, T_target=1.5, shape='parabolic'):
    """Construct GMT anomaly above pre-industrial (deg C):
    - 50 yr linear ramp 0.5 -> T_target (1.5 C)
    - Overshoot above T_target reaching peak P with exact duration D above T_target
    - Return ramp T_target -> T_stab over t_cool = max(50, 50*(T_target - T_stab)) yr
    - Stabilised at T_stab for t_end years
    """
    t_ramp = 50.0
    t_cool = max(50.0, 50.0 * (T_target - T_stab))
    n_tot = int(round((t_ramp + D + t_cool + t_end) / dt_yr))
    t = np.arange(n_tot) * dt_yr
    gmt = np.full(n_tot, T_stab, dtype=np.float64)
    # Ramp in
    m1 = t < t_ramp
    gmt[m1] = 0.5 + (T_target - 0.5) * (t[m1] / t_ramp)
    # Overshoot window [t_ramp, t_ramp + D]
    m2 = (t >= t_ramp) & (t < t_ramp + D)
    if np.any(m2):
        u = (t[m2] - t_ramp) / max(D, 1e-9)
        if shape == 'parabolic':
            gmt[m2] = T_target + 4.0 * (P - T_target) * u * (1.0 - u)
        elif shape == 'cosine':
            gmt[m2] = T_target + (P - T_target) * 0.5 * (1.0 - np.cos(2.0 * np.pi * u))
        elif shape == 'plateau':
            # Trapezoid: 10% rise, 80% flat at P, 10% fall
            prof = np.where(u < 0.1, u / 0.1, np.where(u > 0.9, (1.0 - u) / 0.1, 1.0))
            gmt[m2] = T_target + (P - T_target) * prof
        elif shape == 'asymmetric':
            # Fast rise (15% of D), slow linear drawdown (85% of D) - Bochow-like
            prof = np.where(u < 0.15, u / 0.15, (1.0 - u) / 0.85)
            gmt[m2] = T_target + (P - T_target) * prof
        else:
            raise ValueError(f'Unknown shape: {shape}')
    # Return to T_stab
    m3 = (t >= t_ramp + D) & (t < t_ramp + D + t_cool)
    if np.any(m3):
        gmt[m3] = T_target + (T_stab - T_target) * ((t[m3] - t_ramp - D) / t_cool)
    return gmt


@njit
def generate_block_ar1_noise(n_steps, dt_yr, sigma_ann, phi1, z_draw):
    """Exact variance-preserving AR(1) block-average noise at step dt_yr from annual AR(1).
    Let k = int(round(dt_yr)). For an annual AR(1) X_t = phi X_{t-1} + sqrt(1-phi^2)*sigma*Z_t,
    Wait: generating exact block means by summing k annual steps inside Numba is O(n_steps * k)
    with k = 10 -> trivial cost (~10 us) and mathematically identical across dt_yr refinements!
    To keep reproducible cross-dt comparison, z_draw has length >= n_steps * k.
    """
    k = int(round(dt_yr))
    if k < 1:
        k = 1
    out = np.zeros(n_steps)
    if sigma_ann <= 0.0:
        return out
    sig_eps = sigma_ann * math.sqrt(max(0.0, 1.0 - phi1 * phi1))
    x = sigma_ann * z_draw[0]
    idx = 1
    for n in range(n_steps):
        s = 0.0
        for _j in range(k):
            if idx < len(z_draw):
                x = phi1 * x + sig_eps * z_draw[idx]
                idx += 1
            else:
                x = phi1 * x
            s += x
        out[n] = s / k
    return out


def precompute_structures(nr=81, dt_yr=10.0, t_spin=40000.0):
    """Spin up all 24 structural configurations (3 SMB x 2 dyn x 2 bed x 2 GIA) + No-GIA ablation."""
    structs = []
    for smb_t in [0, 1, 2]:
        for dyn_t in [0, 1]:
            for bed_t in [0, 1]:
                for gia_t in [0, 1]:
                    p = gp.default_params(smb_t, dyn_t, bed_t, gia_t)
                    p['T_cal'] = TCAL_BASE[(smb_t, bed_t)]
                    eq = gp.spinup_equilibrium(p, nr=nr, dt_yr=dt_yr, t_spin=t_spin, calibrate_T=False)
                    structs.append({
                        'id': len(structs),
                        'smb_type': smb_t,
                        'dyn_type': dyn_t,
                        'bed_type': bed_t,
                        'gia_type': gia_t,
                        'name': f"{SMB_NAMES[smb_t]}|{DYN_NAMES[dyn_t]}|{BED_NAMES[bed_t]}|{GIA_NAMES[gia_t]}",
                        'T_cal': p['T_cal'],
                        'eq': eq,
                        'V0': float(eq['V0']),
                        'Hmax': float(eq['H0'].max()),
                    })
    return structs


def compute_structure_thresholds(structs, dt_yr=20.0, t_len=50000.0):
    """Compute deterministic equilibrium stability curve & critical threshold dT_JJA / dGMT for each structure."""
    djs = np.arange(0.0, 3.61, 0.2)
    n_s = int(round(t_len / dt_yr))
    noise = np.zeros(n_s)
    results = []
    for s in structs:
        eq = s['eq']
        p = gp.default_params(s['smb_type'], s['dyn_type'], s['bed_type'], s['gia_type'])
        p['T_cal'] = s['T_cal']
        vols = []
        tcrit_025 = np.nan
        tcrit_080 = np.nan
        tcrit_050 = np.nan
        for dj in djs:
            gmt = np.full(n_s, 0.5 + dj / p['a_jja'])
            vf, _, _, _ = gp.run_trajectory(
                eq['H0'], eq['b0'], eq['b_eq0'], eq['w_mode0'], eq['r'], eq['dr'], dt_yr, gmt, noise,
                s['smb_type'], s['dyn_type'], s['gia_type'],
                p['a_jja'], p['ratio_w_s'], p['lapse'], p['gamma_p'],
                eq['T_sl0'], s['T_cal'], eq['A_seas'], eq['P0'],
                p['albedo_ice'], p['albedo_snow'], p['itm_c1'], p['itm_c2'],
                p['ddf_ice'], p['ddf_snow'], p['refreeze_pdd'], p['sigma_d'], p['beta_atm'],
                p['gamma_sia'], p['slide_mult'], p['q_slide'], p['u0_slide'],
                p['tau_gia_yr'], eq['h_fwd'], eq['h_inv'], eq['h_gain'], eq['h_tau_yr'],
                gp.R_CALV, eq['q_arr'], eq['quot_arr'], eq['cos_arr']
            )
            vols.append(float(vf))
            if np.isnan(tcrit_080) and vf < 0.80 * s['V0']:
                tcrit_080 = float(dj)
            if np.isnan(tcrit_050) and vf < 0.50 * s['V0']:
                tcrit_050 = float(dj)
            if np.isnan(tcrit_025) and vf < 0.25 * s['V0']:
                tcrit_025 = float(dj)
        # Measure e-folding loss timescale tau_loss continuously (no w_mode reset!) at dT_JJA = tcrit_025 + 1.0 C
        dj_fast = (tcrit_025 if np.isfinite(tcrit_025) else 2.2) + 1.0
        t_ef = gp.measure_tau_efold_continuous(
            eq['H0'], eq['b0'], eq['b_eq0'], eq['w_mode0'], eq['r'], eq['dr'], dt_yr,
            0.5 + dj_fast / p['a_jja'], s['V0'], 20000.0,
            s['smb_type'], s['dyn_type'], s['gia_type'],
            p['a_jja'], p['ratio_w_s'], p['lapse'], p['gamma_p'],
            eq['T_sl0'], s['T_cal'], eq['A_seas'], eq['P0'],
            p['albedo_ice'], p['albedo_snow'], p['itm_c1'], p['itm_c2'],
            p['ddf_ice'], p['ddf_snow'], p['refreeze_pdd'], p['sigma_d'], p['beta_atm'],
            p['gamma_sia'], p['slide_mult'], p['q_slide'], p['u0_slide'],
            p['tau_gia_yr'], eq['h_fwd'], eq['h_inv'], eq['h_gain'], eq['h_tau_yr'],
            gp.R_CALV, eq['q_arr'], eq['quot_arr'], eq['cos_arr']
        )
        tau_efold = float(t_ef) if t_ef > 0.0 else np.nan
        # Convert dT_JJA thresholds to GMT_PI via Bochow 2023 eq: dGMT = dT_JJA / 1.19 + 0.5
        results.append({
            'id': s['id'],
            'name': s['name'],
            'smb': SMB_NAMES[s['smb_type']],
            'dyn': DYN_NAMES[s['dyn_type']],
            'bed': BED_NAMES[s['bed_type']],
            'gia': GIA_NAMES[s['gia_type']],
            'T_cal': s['T_cal'],
            'V0_sle': round(s['V0'], 3),
            'Hmax_m': round(s['Hmax'], 1),
            'dT_JJA_grid': [round(float(x), 2) for x in djs],
            'V_eq_sle': [round(x, 3) for x in vols],
            'dT_JJA_crit_080': tcrit_080,
            'dT_JJA_crit_050': tcrit_050,
            'dT_JJA_crit_025': tcrit_025,
            'GMT_crit_080': round(tcrit_080 / 1.19 + 0.5, 3) if np.isfinite(tcrit_080) else None,
            'GMT_crit_050': round(tcrit_050 / 1.19 + 0.5, 3) if np.isfinite(tcrit_050) else None,
            'GMT_crit_025': round(tcrit_025 / 1.19 + 0.5, 3) if np.isfinite(tcrit_025) else None,
            'tau_efold_yr_at_crit_plus_1C': tau_efold if np.isfinite(tau_efold) else None,
            'has_intermediate_state': bool(any(0.25 * s['V0'] <= v <= 0.85 * s['V0'] for v in vols)),
        })
    return results


def sample_truncnorm(rng, mean, std, lo, hi, n):
    a, b = (lo - mean) / std, (hi - mean) / std
    return truncnorm.rvs(a, b, loc=mean, scale=std, size=n, random_state=rng)


def draw_ensemble_members(n_mc, cmip6, seed=SEED, fix_group=None, noise_mode='ar1'):
    """Draw N_MC joint ensemble members covering all 4 uncertainty sources.
    fix_group in {None, 'struct', 'thresh', 'timescale', 'noise'} holds that source at its central value
    for clean variance decomposition / ablation!
    """
    rng = np.random.default_rng(seed)
    # 1. Structural index (0..23)
    if fix_group == 'struct':
        # Reference central structure: dEBM-simple | SIA | RIM | Lingle-Clark (id=0)
        struct_idx = np.zeros(n_mc, dtype=int)
    else:
        # Stratified cyclic draw across 24 structures (lower variance than IID discrete)
        perm = rng.permutation(24)
        struct_idx = np.array([perm[i % 24] for i in range(n_mc)], dtype=int)
        rng.shuffle(struct_idx)

    # 2. Threshold/climate-forcing parameters
    if fix_group == 'thresh':
        a_jja = np.full(n_mc, 1.19)
        ratio_w_s = np.full(n_mc, 1.61)
        gamma_p = np.full(n_mc, 0.036)
        lapse = np.full(n_mc, 6.0)
        albedo_ice = np.full(n_mc, 0.47)
        ddf_ice = np.full(n_mc, 0.0087912)
        dT_res = np.zeros(n_mc)  # residual SMB forcing offset
    else:
        # Combine Bochow 2023 37-model CMIP6 mean (1.19) with CMIP6 inter-model spread (~0.15-0.18)
        a_std = max(0.14, min(0.20, cmip6.get('ssp_a_jja_std', 0.16)))
        a_jja = sample_truncnorm(rng, 1.19, a_std, 0.85, 1.65, n_mc)
        ratio_w_s = sample_truncnorm(rng, 1.61, 0.15, 1.20, 2.10, n_mc)
        gp_std = max(0.010, min(0.015, cmip6.get('ssp_gamma_p_std', 0.012)))
        gamma_p = sample_truncnorm(rng, 0.036, gp_std, 0.010, 0.070, n_mc)
        lapse = rng.uniform(4.5, 7.0, n_mc)
        albedo_ice = rng.uniform(0.41, 0.53, n_mc)       # centered on PISM default 0.47 (Willeit 2026: 0.3-0.5)
        ddf_ice = rng.uniform(0.0074, 0.0102, n_mc)      # centered on EISMINT 0.00879 m i.e./(K d)
        # Residual SMB/threshold uncertainty (centered at 0, generating realistic ~[0.8, 3.0] C emergent spread
        # alongside physical feedbacks a_jja, lapse, gamma_p, albedo_ice/ddf_ice, and 24 model structures)
        dT_res = sample_truncnorm(rng, 0.0, 0.40, -0.90, 1.10, n_mc)

    # 3. Timescale-inducing parameters
    if fix_group == 'timescale':
        E_sia = np.full(n_mc, 3.0)
        slide_mult = np.full(n_mc, 1.0)
        eta_m = np.full(n_mc, 1.0e21)
        tau_gia = np.full(n_mc, 3000.0)
    else:
        E_sia = np.clip(rng.lognormal(math.log(3.0), 0.35, n_mc), 1.5, 6.0)
        slide_mult = rng.uniform(0.75, 1.25, n_mc)
        eta_m = 10.0 ** rng.uniform(math.log10(0.3e21), math.log10(3.0e21), n_mc)
        tau_gia = 10.0 ** rng.uniform(math.log10(1500.0), math.log10(5000.0), n_mc)

    # 4. Internal climate variability parameters (CMIP6 piControl)
    if fix_group == 'noise' or noise_mode == 'none':
        sigma_jja = np.zeros(n_mc)
        phi1 = np.zeros(n_mc)
    elif noise_mode == 'ar1':
        sig_base = cmip6['sigma_jja']
        phi_base = cmip6['phi1_ar1']
        # Draw across CMIP6 model spread too!
        sig_lo, sig_hi = cmip6.get('sigma_jja_range', [sig_base * 0.85, sig_base * 1.15])
        phi_lo, phi_hi = cmip6.get('phi1_range', [max(0.0, phi_base - 0.1), min(0.6, phi_base + 0.1)])
        sigma_jja = rng.uniform(sig_lo, sig_hi, n_mc)
        phi1 = rng.uniform(max(0.0, phi_lo), min(0.65, phi_hi), n_mc)
    elif noise_mode == 'red':
        # Enhanced multidecadal persistence matching CMIP6 10-yr/20-yr block-std ratio!
        # If 10-yr std ratio vs weak AR(1) is ~1.15-1.4, add low-freq decadal AR(1) with phi1=0.80 (~4.5 yr tau)
        # or phi1=0.90 (~9.5 yr tau) preserving marginal interannual sigma_JJA!
        sigma_jja = np.full(n_mc, cmip6['sigma_jja'] * cmip6.get('ratio_10yr_mean', 1.2))
        phi1 = np.full(n_mc, 0.80)
    else:
        raise ValueError(noise_mode)

    return {
        'n_mc': n_mc,
        'struct_idx': struct_idx,
        'a_jja': a_jja,
        'ratio_w_s': ratio_w_s,
        'gamma_p': gamma_p,
        'lapse': lapse,
        'albedo_ice': albedo_ice,
        'ddf_ice': ddf_ice,
        'dT_res': dT_res,
        'E_sia': E_sia,
        'slide_mult': slide_mult,
        'eta_m': eta_m,
        'tau_gia': tau_gia,
        'sigma_jja': sigma_jja,
        'phi1': phi1,
        'seed': seed,
    }


def eval_ensemble_point(structs, members, P, D, T_stab, dt_yr=10.0, t_end=50000.0, shape='parabolic', return_vols=False):
    """Evaluate all N_MC ensemble members at one (P, D, T_stab) pathway.
    Note: Common random numbers keyed by member index i so (P, D) surfaces are smooth!
    For speed, keep precomputed Hankel tau scaling: since tau(k) ~ eta_m linearly, just pass h_tau_yr * (eta_m / 1e21)!
    (Exact linearity of Lingle-Clark viscosity in tau(k)!)
    """
    n_mc = members['n_mc']
    gmt = make_overshoot_series(P, D, T_stab, dt_yr=dt_yr, t_end=t_end, shape=shape)
    n_steps = len(gmt)
    k_yr = int(round(dt_yr))
    v_fins = np.zeros(n_mc)
    v_mins = np.zeros(n_mc)
    v0s = np.zeros(n_mc)

    # Note: single RNG stream reused across members i for fixed (D, T_stab, t_end, dt_yr);
    # for members i >= 1, draws shift when n_ann changes (unbiased across Monte Carlo comparisons).
    n_ann = n_steps * k_yr + 1
    rng_noise = np.random.default_rng(members['seed'] + 100003)

    for i in range(n_mc):
        s = structs[members['struct_idx'][i]]
        eq = s['eq']
        v0s[i] = s['V0']
        if members['sigma_jja'][i] > 0.0:
            z = rng_noise.standard_normal(n_ann)
            noise = generate_block_ar1_noise(n_steps, dt_yr, members['sigma_jja'][i], members['phi1'][i], z)
        else:
            noise = np.zeros(n_steps)
        gamma_sia = 2.0 * members['E_sia'][i] * gp.A_EFF_BASE * ((gp.RHO_I * gp.G) ** 3) / 5.0
        h_tau_scaled = eq['h_tau_yr'] * (members['eta_m'][i] / 1.0e21)
        s0_ref = eq['H0'] + eq['b0']
        vf, vm, _, _ = gp.run_trajectory_fast(
            eq['H0'], eq['b0'], eq['b_eq0'], eq['w_mode0'], eq['r'], eq['dr'], dt_yr,
            gmt, noise,
            s['smb_type'], s['dyn_type'], s['gia_type'],
            members['a_jja'][i], members['ratio_w_s'][i], members['lapse'][i], members['gamma_p'][i],
            eq['T_sl0'], s['T_cal'] + members['dT_res'][i], eq['A_seas'], eq['P0'],
            members['albedo_ice'][i], 0.82, 20.0, -50.0,
            members['ddf_ice'][i], 0.0032967, 0.60, 5.0, 1.5,
            gamma_sia, members['slide_mult'][i], 0.5, 100.0 / gp.SEC_YR,
            members['tau_gia'][i], eq['h_fwd'], eq['h_inv'], eq['h_gain'], h_tau_scaled,
            gp.R_CALV, eq['q_arr'], eq['quot_arr'], eq['cos_arr'],
            s0_ref, 6.0, 0.036
        )
        v_fins[i] = vf
        v_mins[i] = vm

    rel = v_fins / v0s
    p025 = float(np.mean(rel < 0.25))
    p050 = float(np.mean(rel < 0.50))
    p080 = float(np.mean(rel < 0.80))
    res = {
        'P': float(P), 'D': float(D), 'T_stab': float(T_stab),
        'p_tip_025': p025, 'p_tip_050': p050, 'p_tip_080': p080,
        'mean_slr_final': float(np.mean(v0s - v_fins)),
        'p95_slr_final': float(np.percentile(v0s - v_fins, 95)),
        'mean_slr_max': float(np.mean(v0s - v_mins)),
        'se_025': float(math.sqrt(max(1e-9, p025 * (1.0 - p025)) / n_mc)),
        'se_080': float(math.sqrt(max(1e-9, p080 * (1.0 - p080)) / n_mc)),
    }
    if return_vols:
        res['v_fins'] = v_fins
        res['v0s'] = v0s
    return res


def ritchie_fold_baseline(P_grid, D_grid, T_stab, thresh_tuple=(0.8, 1.5, 3.0), tau_tuple=(1000.0, 10000.0, 15000.0), n_samples=50000, seed=1):
    """Exact fold inverse-square law baseline from Ritchie et al. (2026) Overshoots_review/GTP_paper_overshoots_Fig4.py!
    Formula: D_crit^2 = 6 * tau^2 * T_crit * (P - T_stab) / (P - T_crit)^2  (for P > T_crit >= T_stab).
    For T_crit < T_stab, the system tips even for D -> 0 (persistent exceedance).
    """
    def fun(x, lo, cen, hi):
        return np.array([exponnorm.ppf(0.05, x[0], x[1], x[2]) - lo,
                         exponnorm.ppf(0.95, x[0], x[1], x[2]) - hi,
                         exponnorm.ppf(0.50, x[0], x[1], x[2]) - cen])
    res_t = least_squares(fun, [1.0, thresh_tuple[1], 0.5], args=thresh_tuple)
    res_tau = least_squares(fun, [1.0, tau_tuple[1], 1000.0], args=tau_tuple, ftol=1e-12)
    rng = np.random.default_rng(seed)
    Tc = exponnorm.rvs(*res_t.x, size=n_samples, random_state=rng)
    Tc = Tc[(Tc >= thresh_tuple[0]) & (Tc <= thresh_tuple[2])]
    tau = exponnorm.rvs(*res_tau.x, size=n_samples, random_state=rng)
    tau = tau[(tau >= tau_tuple[0]) & (tau <= tau_tuple[2])]
    n = min(len(Tc), len(tau))
    Tc, tau = Tc[:n], tau[:n]
    P_mat = np.zeros((len(P_grid), len(D_grid)))
    for i, P in enumerate(P_grid):
        for j, D in enumerate(D_grid):
            # Case 1: T_crit < T_stab and P > T_crit -> tips for any D
            c1 = (Tc < T_stab) & (P > Tc)
            # Case 2: T_stab <= T_crit < P -> fold inverse-square duration limit
            c2 = (Tc >= T_stab) & (P > Tc)
            hit = np.zeros(n, dtype=bool)
            hit[c1] = True
            if np.any(c2):
                dc2 = 6.0 * (tau[c2] ** 2) * Tc[c2] * (P - T_stab) / ((P - Tc[c2]) ** 2)
                hit[c2] = (D ** 2) > dc2
            P_mat[i, j] = float(np.mean(hit))
    return P_mat, {'thresh_fit': [float(x) for x in res_t.x], 'tau_fit': [float(x) for x in res_tau.x], 'n_eff': int(n)}


def recalibrated_fold_law(P_grid, D_grid, T_stab, Tc_samples, tau_samples, midbin_shift=0.125):
    """Same fold inverse-square law, plugged directly with our ensemble's OWN emergent (T_crit, tau)!
    Applies mid-bin correction (Tc - 0.125 C) because gmt_scan uses 0.25 C steps recording upper edge.
    Isolates genuine process-based / structural / stochastic departure from literature prior mismatch.
    """
    valid = np.isfinite(Tc_samples) & np.isfinite(tau_samples)
    Tc = Tc_samples[valid] - midbin_shift
    tau = tau_samples[valid]
    P_mat = np.zeros((len(P_grid), len(D_grid)))
    for i, P in enumerate(P_grid):
        for j, D in enumerate(D_grid):
            c1 = (Tc < T_stab) & (P > Tc)
            c2 = (Tc >= T_stab) & (P > Tc)
            hit = np.zeros(len(Tc), dtype=bool)
            hit[c1] = True
            if np.any(c2):
                dc2 = 6.0 * (tau[c2] ** 2) * Tc[c2] * (P - T_stab) / ((P - Tc[c2]) ** 2)
                hit[c2] = (D ** 2) > dc2
            P_mat[i, j] = float(np.mean(hit))
    return P_mat


def extract_D_contours(P_grid, D_grid, P_mat, levels=(0.05, 0.10, 0.25, 0.50)):
    """Extract critical duration D_max(P | risk=r) by log-D linear interpolation for each P."""
    logD = np.log10(D_grid)
    out = {}
    for r in levels:
        d_lim = []
        for i in range(len(P_grid)):
            row = P_mat[i, :]
            if row[0] >= r:
                d_lim.append(0.0)  # unsafe even at shortest duration
            elif row[-1] < r:
                d_lim.append(None) # safe across entire D range
            else:
                # first index where row >= r
                k = int(np.argmax(row >= r))
                y0, y1 = row[k - 1], row[k]
                frac = (r - y0) / max(y1 - y0, 1e-12)
                d_lim.append(round(float(10.0 ** (logD[k - 1] + frac * (logD[k] - logD[k - 1]))), 1))
        out[f'{r:.2f}'] = d_lim
    return out


def compute_emergent_member_thresholds(structs, members, dt_yr=20.0, t_len=50000.0):
    """Find emergent equilibrium GMT_crit (for 0.25 V0 and 0.80 V0) and tau_loss for first N_sub members."""
    n_sub = min(members['n_mc'], 192)
    n_s = int(round(t_len / dt_yr))
    nz = np.zeros(n_s)
    tc025 = np.full(n_sub, np.nan)
    tc080 = np.full(n_sub, np.nan)
    taus = np.full(n_sub, np.nan)
    gmt_scan = np.arange(0.00, 4.51, 0.25)
    for i in range(n_sub):
        s = structs[members['struct_idx'][i]]
        eq = s['eq']
        s0_ref = eq['H0'] + eq['b0']
        gamma_sia = 2.0 * members['E_sia'][i] * gp.A_EFF_BASE * ((gp.RHO_I * gp.G) ** 3) / 5.0
        h_tau_scaled = eq['h_tau_yr'] * (members['eta_m'][i] / 1.0e21)
        for gm in gmt_scan:
            vf, _, _, _ = gp.run_trajectory_fast(
                eq['H0'], eq['b0'], eq['b_eq0'], eq['w_mode0'], eq['r'], eq['dr'], dt_yr,
                np.full(n_s, gm), nz,
                s['smb_type'], s['dyn_type'], s['gia_type'],
                members['a_jja'][i], members['ratio_w_s'][i], members['lapse'][i], members['gamma_p'][i],
                eq['T_sl0'], s['T_cal'] + members['dT_res'][i], eq['A_seas'], eq['P0'],
                members['albedo_ice'][i], 0.82, 20.0, -50.0,
                members['ddf_ice'][i], 0.0032967, 0.60, 5.0, 1.5,
                gamma_sia, members['slide_mult'][i], 0.5, 100.0 / gp.SEC_YR,
                members['tau_gia'][i], eq['h_fwd'], eq['h_inv'], eq['h_gain'], h_tau_scaled,
                gp.R_CALV, eq['q_arr'], eq['quot_arr'], eq['cos_arr'],
                s0_ref, 6.0, 0.036
            )
            rel = vf / s['V0']
            if np.isnan(tc080[i]) and rel < 0.80:
                tc080[i] = gm
            if np.isnan(tc025[i]) and rel < 0.25:
                tc025[i] = gm
                break
        # Estimate loss timescale tau_efold continuously (preserving w_mode!) at T_crit + 1.0 C
        if np.isfinite(tc025[i]):
            t_ef = gp.measure_tau_efold_continuous(
                eq['H0'], eq['b0'], eq['b_eq0'], eq['w_mode0'], eq['r'], eq['dr'], dt_yr,
                tc025[i] + 1.0, s['V0'], 20000.0,
                s['smb_type'], s['dyn_type'], s['gia_type'],
                members['a_jja'][i], members['ratio_w_s'][i], members['lapse'][i], members['gamma_p'][i],
                eq['T_sl0'], s['T_cal'] + members['dT_res'][i], eq['A_seas'], eq['P0'],
                members['albedo_ice'][i], 0.82, 20.0, -50.0,
                members['ddf_ice'][i], 0.0032967, 0.60, 5.0, 1.5,
                gamma_sia, members['slide_mult'][i], 0.5, 100.0 / gp.SEC_YR,
                members['tau_gia'][i], eq['h_fwd'], eq['h_inv'], eq['h_gain'], h_tau_scaled,
                gp.R_CALV, eq['q_arr'], eq['quot_arr'], eq['cos_arr'],
                s0_ref, 6.0, 0.036
            )
            if t_ef > 0.0:
                taus[i] = float(t_ef)
    return tc025, tc080, taus


def main():
    t_start = time.time()
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
    os.makedirs(out_dir, exist_ok=True)
    cmip6 = load_cmip6_calibration()
    print('CMIP6 calibration loaded:', json.dumps(cmip6, indent=2))

    # 1. Precompute 24 structural models at nominal nr=41 (dr=25.0 km), dt=20 yr
    #    (validated against nr=61, 81, 161 and dt=10, 5 yr in convergence table below!)
    NR_NOM = 41
    DT_NOM = 20.0
    TEND_NOM = 40000.0
    print(f'\n[1/7] Spinning up 24 structural GrIS PDE models (nr={NR_NOM}, dr=25.0 km, dt={DT_NOM} yr, 40 kyr)...')
    structs = precompute_structures(nr=NR_NOM, dt_yr=DT_NOM, t_spin=40000.0)
    struct_diag = compute_structure_thresholds(structs, dt_yr=DT_NOM, t_len=50000.0)
    for d in struct_diag:
        print(f"  [{d['id']:2d}] {d['name']:44s} V0={d['V0_sle']:.2f} Hm={d['Hmax_m']:.0f}m "
              f"dTJJA_080={d['dT_JJA_crit_080']} dTJJA_025={d['dT_JJA_crit_025']} "
              f"GMT_025={d['GMT_crit_025']} tau={d['tau_efold_yr_at_crit_plus_1C']} int={d['has_intermediate_state']}")

    # No-GIA ablation check (with corrected depressed initial bed!)
    p_nogia = gp.default_params(0, 0, 0, 2); p_nogia['T_cal'] = TCAL_BASE[(0, 0)]
    eq_ng = gp.spinup_equilibrium(p_nogia, nr=NR_NOM, dt_yr=DT_NOM, t_spin=40000.0, calibrate_T=False)
    ng_curve = []
    for dj in np.arange(0.0, 3.61, 0.4):
        vf, _, _, _ = gp.run_trajectory(
            eq_ng['H0'], eq_ng['b0'], eq_ng['b_eq0'], eq_ng['w_mode0'], eq_ng['r'], eq_ng['dr'], 20.0,
            np.full(2500, 0.5 + dj / 1.19), np.zeros(2500),
            0, 0, 2, 1.19, 1.61, 6.0, 0.036,
            eq_ng['T_sl0'], p_nogia['T_cal'], eq_ng['A_seas'], eq_ng['P0'],
            0.47, 0.82, 20.0, -50.0, 0.0087912, 0.0032967, 0.60, 5.0, 1.5,
            p_nogia['gamma_sia'], 1.0, 0.5, 100.0 / gp.SEC_YR, 3000.0,
            eq_ng['h_fwd'], eq_ng['h_inv'], eq_ng['h_gain'], eq_ng['h_tau_yr'],
            gp.R_CALV, eq_ng['q_arr'], eq_ng['quot_arr'], eq_ng['cos_arr']
        )
        ng_curve.append({'dT_JJA': round(float(dj), 1), 'V_sle': round(float(vf), 3)})
    print('  No-GIA ablation (dEBM|SIA|RIM, depressed init bed):', ng_curve)

    with open(os.path.join(out_dir, 'structural_models.json'), 'w') as f:
        json.dump({'models': struct_diag, 'no_gia_ablation': ng_curve, 'cmip6_used': cmip6}, f, indent=2)

    # 2. Emergent (T_crit, tau_loss) distribution across the SAME N_MC_GRID=144 stratified ensemble
    #    used on the (P, D) grid (for exact member-by-member pairing with recalibrated fold law!)
    N_MC_GRID = 144  # 6 stratified draws per each of 24 structures
    print(f'\n[2/7] Drawing full uncertainty ensemble (N_MC={N_MC_GRID}) & computing uncensored emergent (T_crit, tau)...')
    members_grid = draw_ensemble_members(N_MC_GRID, cmip6, seed=SEED, noise_mode='ar1')
    tc025, tc080, taus = compute_emergent_member_thresholds(structs, members_grid, dt_yr=DT_NOM, t_len=50000.0)
    emergent_stats = {
        'n_sampled': int(len(tc025)),
        'gmt_scan_min': 0.0,
        'gmt_scan_max': 4.5,
        'gmt_scan_step': 0.25,
        'GMT_crit_025_pct': {p: round(float(np.nanpercentile(tc025, p)), 3) for p in [5, 10, 25, 50, 75, 90, 95]},
        'GMT_crit_080_pct': {p: round(float(np.nanpercentile(tc080, p)), 3) for p in [5, 10, 25, 50, 75, 90, 95]},
        'tau_efold_yr_pct': {p: round(float(np.nanpercentile(taus, p)), 1) for p in [5, 10, 25, 50, 75, 90, 95]},
        'frac_tipped_by_4.5C': float(np.mean(np.isfinite(tc025))),
        'tc025_samples': [None if np.isnan(x) else round(float(x), 3) for x in tc025],
        'tc080_samples': [None if np.isnan(x) else round(float(x), 3) for x in tc080],
        'tau_samples': [None if np.isnan(x) else round(float(x), 1) for x in taus],
    }
    print('  Emergent GMT_crit (0.25 V0):', emergent_stats['GMT_crit_025_pct'])
    print('  Emergent GMT_crit (0.80 V0):', emergent_stats['GMT_crit_080_pct'])
    print('  Emergent tau_efold (yr):    ', emergent_stats['tau_efold_yr_pct'])

    # 3. Full probabilistic (P, D) maps across T_stab in {0.5, 1.0, 1.25, 1.5} C + no-overshoot baseline
    P_grid = np.array([1.75, 2.25, 2.75, 3.25, 4.0, 5.0, 6.0, 7.5])
    D_grid = np.array([100.0, 200.0, 400.0, 800.0, 1500.0, 3000.0, 6000.0])
    T_stabs = [0.5, 1.0, 1.25, 1.5]
    print(f'\n[3/7] Computing (P, D) risk surfaces: {len(T_stabs)} T_stab x {len(P_grid)} P x {len(D_grid)} D x {N_MC_GRID} MC...')
    surfaces = {}
    no_ovr_base = {}
    fold_lit = {}
    fold_recal = {}
    contours = {}
    contours_080 = {}
    contours_fold_lit = {}
    contours_fold_recal = {}
    for T_stab in T_stabs:
        tk = f'{T_stab:.2f}'
        r_no = eval_ensemble_point(structs, members_grid, T_stab, 0.0, T_stab, dt_yr=DT_NOM, t_end=TEND_NOM)
        no_ovr_base[tk] = {
            'p_tip_025': round(r_no['p_tip_025'], 4),
            'p_tip_050': round(r_no['p_tip_050'], 4),
            'p_tip_080': round(r_no['p_tip_080'], 4),
            'mean_slr_final_m': round(r_no['mean_slr_final'], 3),
            'se_025': round(r_no['se_025'], 4),
        }
        P025 = np.zeros((len(P_grid), len(D_grid)))
        P050 = np.zeros((len(P_grid), len(D_grid)))
        P080 = np.zeros((len(P_grid), len(D_grid)))
        SLR_m = np.zeros((len(P_grid), len(D_grid)))
        SLR_95 = np.zeros((len(P_grid), len(D_grid)))
        for i, P in enumerate(P_grid):
            for j, D in enumerate(D_grid):
                r = eval_ensemble_point(structs, members_grid, P, D, T_stab, dt_yr=DT_NOM, t_end=TEND_NOM)
                P025[i, j] = r['p_tip_025']
                P050[i, j] = r['p_tip_050']
                P080[i, j] = r['p_tip_080']
                SLR_m[i, j] = r['mean_slr_final']
                SLR_95[i, j] = r['p95_slr_final']
        surfaces[tk] = {
            'p_tip_025': np.round(P025, 4).tolist(),
            'p_tip_050': np.round(P050, 4).tolist(),
            'p_tip_080': np.round(P080, 4).tolist(),
            'mean_slr_final_m': np.round(SLR_m, 3).tolist(),
            'p95_slr_final_m': np.round(SLR_95, 3).tolist(),
        }
        contours[tk] = extract_D_contours(P_grid, D_grid, P025)
        contours_080[tk] = extract_D_contours(P_grid, D_grid, P080)
        fl_mat, fl_meta = ritchie_fold_baseline(P_grid, D_grid, T_stab)
        fr_mat = recalibrated_fold_law(P_grid, D_grid, T_stab, tc025, taus, midbin_shift=0.125)
        fold_lit[tk] = np.round(fl_mat, 4).tolist()
        fold_recal[tk] = np.round(fr_mat, 4).tolist()
        contours_fold_lit[tk] = extract_D_contours(P_grid, D_grid, fl_mat)
        contours_fold_recal[tk] = extract_D_contours(P_grid, D_grid, fr_mat)
        print(f"  T_stab={T_stab:.2f} C (no-ovr={r_no['p_tip_025']:.3f}) done ({time.time()-t_start:.1f}s) | "
              f"P=4.0 D=1500: p025={P025[4,4]:.3f}, p080={P080[4,4]:.3f}, fold_lit={fl_mat[4,4]:.3f}, fold_recal={fr_mat[4,4]:.3f}")

    # 4. Four-way Variance Decomposition + structural-axis tipping probabilities
    print('\n[4/7] Computing 4-way variance decomposition & structural-axis breakdown...')
    vd_points = [
        (3.25, 1500.0, 1.0),
        (4.0, 1500.0, 1.0),
        (5.0, 1500.0, 1.0),
        (4.0, 1500.0, 1.5),
    ]
    vd_results = []
    N_VD = 192
    for (P, D, Ts) in vd_points:
        base_r = eval_ensemble_point(structs, draw_ensemble_members(N_VD, cmip6, seed=SEED + 7), P, D, Ts, dt_yr=20.0, t_end=40000.0, return_vols=True)
        # Compute conditional variance drop when each group is held fixed (main/total impact proxy)
        groups = ['struct', 'thresh', 'timescale', 'noise']
        fixed_probs = {}
        # ALSO compute single-factor-active variance: fix all OTHER 3 groups, vary only g!
        rel_base = (base_r['v_fins'] / base_r['v0s']) < 0.25
        tot_var = float(np.var(rel_base.astype(float)))
        for grp in groups:
            mg = draw_ensemble_members(N_VD, cmip6, seed=SEED + 7, fix_group=grp)
            rg = eval_ensemble_point(structs, mg, P, D, Ts, dt_yr=20.0, t_end=40000.0, return_vols=True)
            yg = (rg['v_fins'] / rg['v0s']) < 0.25
            fixed_probs[grp] = {
                'p_tip_025_when_fixed': round(float(np.mean(yg)), 4),
                'var_when_fixed': round(float(np.var(yg.astype(float))), 4),
                'delta_p_vs_full': round(float(np.mean(yg) - base_r['p_tip_025']), 4),
                'mean_abs_vol_shift_m': round(float(np.mean(np.abs((rg['v_fins'] - base_r['v_fins'])))), 3),
                'slr_std_when_fixed_m': round(float(np.std(rg['v0s'] - rg['v_fins'])), 3),
            }
        # Exact ANOVA on continuous SLR_final across the 24 structures (between-structure vs within-structure variance!)
        ms = draw_ensemble_members(N_VD, cmip6, seed=SEED + 7)
        slr = base_r['v0s'] - base_r['v_fins']
        s_idx = ms['struct_idx']
        grand = np.mean(slr)
        ss_tot = float(np.sum((slr - grand) ** 2))
        ss_bet = sum(float(np.sum(s_idx == k) * (np.mean(slr[s_idx == k]) - grand) ** 2) for k in range(24) if np.any(s_idx == k))
        # Also break down by SMB, dyn, bed, GIA marginal means
        def _eta2(labels):
            ss = sum(float(np.sum(labels == u) * (np.mean(slr[labels == u]) - grand) ** 2) for u in np.unique(labels))
            return round(ss / max(ss_tot, 1e-12), 4)
        smb_l = np.array([structs[k]['smb_type'] for k in s_idx])
        dyn_l = np.array([structs[k]['dyn_type'] for k in s_idx])
        bed_l = np.array([structs[k]['bed_type'] for k in s_idx])
        gia_l = np.array([structs[k]['gia_type'] for k in s_idx])
        vd_results.append({
            'P': P, 'D': D, 'T_stab': Ts,
            'full_p025': round(base_r['p_tip_025'], 4),
            'full_p080': round(base_r['p_tip_080'], 4),
            'full_bern_var': round(tot_var, 4),
            'full_slr_std_m': round(float(np.std(slr)), 3),
            'fixed_ablation': fixed_probs,
            'slr_eta2_all_24_structures': round(ss_bet / max(ss_tot, 1e-12), 4),
            'slr_eta2_by_axis': {'SMB': _eta2(smb_l), 'dynamics': _eta2(dyn_l), 'bed_regime': _eta2(bed_l), 'GIA': _eta2(gia_l)},
        })
        print(f"  VD ({P}, {D}, Ts={Ts}): p025={base_r['p_tip_025']:.3f}, SLR_std={np.std(slr):.2f}m, "
              f"eta2_struct={ss_bet/max(ss_tot,1e-12):.3f} (bed={_eta2(bed_l)}, SMB={_eta2(smb_l)}, GIA={_eta2(gia_l)}, dyn={_eta2(dyn_l)})")

    # 4b. Single-factor-active (main-effect) variance check & structural-axis tipping probs at (4.0, 1500, Ts=1.0)
    m_base = draw_ensemble_members(144, cmip6, seed=SEED + 7)
    r_f = eval_ensemble_point(structs, m_base, 4.0, 1500.0, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True)
    var_f_slr = float(np.var(r_f['v0s'] - r_f['v_fins']))
    main_effects = {}
    for active in ['struct', 'thresh', 'timescale', 'noise']:
        ma = draw_ensemble_members(144, cmip6, seed=SEED + 7)
        if active != 'struct':
            ma['struct_idx'] = np.zeros(144, dtype=int)
        if active != 'thresh':
            ma['a_jja'] = np.full(144, 1.19); ma['ratio_w_s'] = np.full(144, 1.61)
            ma['gamma_p'] = np.full(144, 0.036); ma['lapse'] = np.full(144, 6.0)
            ma['albedo_ice'] = np.full(144, 0.47); ma['ddf_ice'] = np.full(144, 0.0087912); ma['dT_res'] = np.zeros(144)
        if active != 'timescale':
            ma['E_sia'] = np.full(144, 3.0); ma['slide_mult'] = np.full(144, 1.0)
            ma['eta_m'] = np.full(144, 1.0e21); ma['tau_gia'] = np.full(144, 3000.0)
        if active != 'noise':
            ma['sigma_jja'] = np.zeros(144); ma['phi1'] = np.zeros(144)
        ra = eval_ensemble_point(structs, ma, 4.0, 1500.0, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True)
        sa = ra['v0s'] - ra['v_fins']
        main_effects[active] = {
            'p_tip_025': round(ra['p_tip_025'], 4),
            'p_tip_080': round(ra['p_tip_080'], 4),
            'slr_std_m': round(float(np.std(sa)), 3),
            'slr_var_ratio_vs_full': round(float(np.var(sa) / max(var_f_slr, 1e-12)), 4),
        }
    print('  Single-factor main effects @ (4.0, 1500, Ts=1.0):', {k: v['slr_std_m'] for k, v in main_effects.items()})
    yf = (r_f['v_fins'] / r_f['v0s']) < 0.25
    yf8 = (r_f['v_fins'] / r_f['v0s']) < 0.80
    struct_axis_probs = {}
    for ax_name, key, names in [('SMB', 'smb_type', SMB_NAMES), ('dynamics', 'dyn_type', DYN_NAMES),
                                ('bed_regime', 'bed_type', BED_NAMES), ('GIA', 'gia_type', GIA_NAMES)]:
        labels = np.array([structs[k][key] for k in m_base['struct_idx']])
        struct_axis_probs[ax_name] = {
            names[u]: {
                'p025': round(float(np.mean(yf[labels == u])), 4),
                'p080': round(float(np.mean(yf8[labels == u])), 4),
                'mean_slr_m': round(float(np.mean((r_f['v0s'] - r_f['v_fins'])[labels == u])), 3),
            } for u in np.unique(labels)
        }

    # 5. Trajectory-shape & red-noise persistence sensitivity at T_stab = 1.0 C
    print('\n[5/7] Trajectory-shape and red-noise persistence sensitivities...')
    shape_res = {}
    m_sens = draw_ensemble_members(144, cmip6, seed=SEED + 19, noise_mode='ar1')
    m_red = draw_ensemble_members(144, cmip6, seed=SEED + 19, noise_mode='red')
    m_nonoise = draw_ensemble_members(144, cmip6, seed=SEED + 19, noise_mode='none')
    test_pts = [(3.25, 1500.0), (4.0, 1500.0), (5.0, 800.0), (5.0, 1500.0), (6.0, 800.0)]
    for shp in ['parabolic', 'cosine', 'plateau', 'asymmetric']:
        shape_res[shp] = [
            eval_ensemble_point(structs, m_sens, P, D, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, shape=shp)
            for (P, D) in test_pts
        ]
    noise_res = {
        'none': [eval_ensemble_point(structs, m_nonoise, P, D, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM) for (P, D) in test_pts],
        'ar1_cmip6': shape_res['parabolic'],
        'red_multidecadal': [eval_ensemble_point(structs, m_red, P, D, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM) for (P, D) in test_pts],
        'near_threshold_Ts1.25_none': eval_ensemble_point(structs, draw_ensemble_members(144, cmip6, seed=SEED + 23, noise_mode='none'), 2.5, 400.0, 1.25, dt_yr=DT_NOM, t_end=TEND_NOM),
        'near_threshold_Ts1.25_ar1': eval_ensemble_point(structs, draw_ensemble_members(144, cmip6, seed=SEED + 23, noise_mode='ar1'), 2.5, 400.0, 1.25, dt_yr=DT_NOM, t_end=TEND_NOM),
        'near_threshold_Ts1.25_red': eval_ensemble_point(structs, draw_ensemble_members(144, cmip6, seed=SEED + 23, noise_mode='red'), 2.5, 400.0, 1.25, dt_yr=DT_NOM, t_end=TEND_NOM),
    }
    print('  Shape p025 @ (5.0, 1500, Ts=1.0):', {k: round(v[3]['p_tip_025'], 3) for k, v in shape_res.items()})
    print('  Noise p025 @ (2.5, 400, Ts=1.25):', {k: round(noise_res[k]['p_tip_025'], 3) for k in ['near_threshold_Ts1.25_none', 'near_threshold_Ts1.25_ar1', 'near_threshold_Ts1.25_red']})

    # 6. Comparison to Willeit et al. (2026) EarthArXiv SLR_10kyr vs peak warming
    print('\n[6/7] Computing 10-kyr SLR vs peak global warming (comparison to Willeit et al. 2026)...')
    willeit_cmp = []
    m_w = draw_ensemble_members(192, cmip6, seed=SEED + 31, noise_mode='ar1')
    for P in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0]:
        # Slow natural-tail-like 1000-yr overshoot returning toward 1.0 C (comparable to SSP-like peaks over 10 kyr)
        r10 = eval_ensemble_point(structs, m_w, P, 1000.0, 1.0, dt_yr=20.0, t_end=10000.0)
        # Willeit 2026 Eq. 1 (with orbital forcing): SLR_10kyr = 0.2 + 0.2*P + 1.5*max(0, P - 1.5)
        w_eq1 = 0.2 + 0.2 * P + 1.5 * max(0.0, P - 1.5)
        willeit_cmp.append({'P_peak': P, 'ens_mean_SLR10kyr_m': r10['mean_slr_final'], 'ens_p95_SLR10kyr_m': r10['p95_slr_final'], 'willeit2026_eq1_m': round(w_eq1, 3)})
    print('  Willeit 2026 comparison:', [(x['P_peak'], round(x['ens_mean_SLR10kyr_m'], 2), x['willeit2026_eq1_m']) for x in willeit_cmp])

    # 7. Convergence table (+ one refinement beyond nominal!)
    print('\n[7/7] Running convergence table (nr, dt, t_end, N_MC)...')
    conv_pt = (4.0, 1500.0, 1.0)
    conv = {'grid_dt': [], 't_end': [], 'n_mc': []}
    # Spatial grid & dt convergence on 4 representative structures (dEBM/PDD/EBM-c x RIM/FLAT, SIA, Lingle-Clark)
    for nr, dt in [(41, 40.0), (41, 20.0), (61, 20.0), (81, 20.0), (81, 10.0), (81, 5.0), (161, 10.0)]:
        st_sub = []
        for (smb_t, bed_t) in [(0, 0), (0, 1), (1, 0), (2, 1)]:
            p = gp.default_params(smb_t, 0, bed_t, 0); p['T_cal'] = TCAL_BASE[(smb_t, bed_t)]
            eq = gp.spinup_equilibrium(p, nr=nr, dt_yr=dt, t_spin=35000.0, calibrate_T=False)
            st_sub.append({'smb_type': smb_t, 'dyn_type': 0, 'bed_type': bed_t, 'gia_type': 0, 'T_cal': p['T_cal'], 'eq': eq, 'V0': float(eq['V0'])})
        m_c = draw_ensemble_members(96, cmip6, seed=SEED + 99)
        m_c['struct_idx'] = np.arange(96) % 4
        rc = eval_ensemble_point(st_sub, m_c, conv_pt[0], conv_pt[1], conv_pt[2], dt_yr=dt, t_end=40000.0)
        conv['grid_dt'].append({'nr': nr, 'dr_km': round(gp.R_DOM / (nr - 1) / 1e3, 2), 'dt_yr': dt,
                                'p025': round(rc['p_tip_025'], 4), 'p080': round(rc['p_tip_080'], 4),
                                'mean_slr_m': round(rc['mean_slr_final'], 3)})
        print(f"  conv grid/dt nr={nr:3d} dt={dt:4.1f} -> p025={rc['p_tip_025']:.4f}, p080={rc['p_tip_080']:.4f}, mean_SLR={rc['mean_slr_final']:.3f}m")
    # Horizon convergence t_end in {20, 40, 60, 100} kyr
    m_h = draw_ensemble_members(144, cmip6, seed=SEED)
    for tend in [20000.0, 40000.0, 60000.0, 100000.0]:
        rh = eval_ensemble_point(structs, m_h, conv_pt[0], conv_pt[1], conv_pt[2], dt_yr=20.0, t_end=tend)
        conv['t_end'].append({'t_end_kyr': tend / 1000.0, 'p025': round(rh['p_tip_025'], 4),
                              'p080': round(rh['p_tip_080'], 4), 'mean_slr_m': round(rh['mean_slr_final'], 3)})
        print(f"  conv t_end={tend/1e3:5.0f}kyr -> p025={rh['p_tip_025']:.4f}, p080={rh['p_tip_080']:.4f}, mean_SLR={rh['mean_slr_final']:.3f}m")
    # MC convergence N_MC in {144, 288, 576, 1152}
    for nmc in [144, 288, 576, 1152]:
        m_n = draw_ensemble_members(nmc, cmip6, seed=SEED)
        rn = eval_ensemble_point(structs, m_n, conv_pt[0], conv_pt[1], conv_pt[2], dt_yr=20.0, t_end=40000.0)
        conv['n_mc'].append({'n_mc': nmc, 'p025': round(rn['p_tip_025'], 4), 'se_025': round(rn['se_025'], 4),
                             'p080': round(rn['p_tip_080'], 4), 'se_080': round(rn['se_080'], 4),
                             'mean_slr_m': round(rn['mean_slr_final'], 3)})
        print(f"  conv N_MC={nmc:4d} -> p025={rn['p_tip_025']:.4f} +/- {rn['se_025']:.4f}, p080={rn['p_tip_080']:.4f}")

    # Save master JSON output
    master = {
        'element': 'Greenland Ice Sheet (GrIS)',
        'T_target_C': 1.5,
        'P_grid_C': P_grid.tolist(),
        'D_grid_yr': D_grid.tolist(),
        'T_stabs_C': T_stabs,
        'N_MC_grid': N_MC_GRID,
        'nr': NR_NOM, 'dr_km': gp.R_DOM / (NR_NOM - 1) / 1e3, 'dt_yr': DT_NOM, 't_end_yr': TEND_NOM,
        'cmip6_calibration': cmip6,
        'emergent_distributions': emergent_stats,
        'surfaces': surfaces,
        'no_overshoot_baseline': no_ovr_base,
        'fold_lit_surfaces': fold_lit,
        'fold_recal_surfaces': fold_recal,
        'contours_Dmax_025': contours,
        'contours_Dmax_080': contours_080,
        'contours_Dmax_fold_lit': contours_fold_lit,
        'contours_Dmax_fold_recal': contours_fold_recal,
        'variance_decomposition': vd_results,
        'single_factor_main_effects_P4.0_D1500_Ts1.0': main_effects,
        'structural_axis_probs_P4.0_D1500_Ts1.0': struct_axis_probs,
        'trajectory_shape_sensitivity': shape_res,
        'noise_persistence_sensitivity': noise_res,
        'willeit2026_comparison': willeit_cmp,
        'convergence': conv,
        'elapsed_s': round(time.time() - t_start, 1),
    }
    with open(os.path.join(out_dir, 'gris_overshoot_prob.json'), 'w') as f:
        json.dump(master, f, indent=2)
    print(f'\nDONE! Saved gris_overshoot_prob.json in {time.time()-t_start:.1f}s')


if __name__ == '__main__':
    main()
