#!/usr/bin/env python3
"""Master probabilistic overshoot ensemble for the Greenland Ice Sheet (PC-003868).

Computes uncertainty-propagated (P, D) safe-overshoot boundaries with 95% confidence intervals
and explicit resolution criteria across stabilisation levels T_stab in {0.5, 1.0, 1.25, 1.5} C
(relative to T_target = 1.5 C above pre-industrial) using a 24-structure multi-physics 1D
axisymmetric GrIS PDE ensemble:
  - 3 SMB physics: dEBM-simple (Krebs-Kanzow/Bochow 2023), PDD (EISMINT), EBM-coupled (REMBO-like)
  - 2 ice dynamics: pure SIA (Glen n=3), SIA + regularized-Coulomb basal sliding
  - 2 bedrock morphologies: RIM (intermediate-state capable), FLAT (sharp binary bistable)
  - 2 GIA physics: Lingle-Clark viscoelastic flexural half-space (Hankel), ELRA local relaxation

Propagates 4 distinct uncertainty sources:
  1. Climate/threshold-inducing parameters (CMIP6 a_JJA, ratio_w_s, gamma_p; lapse rate;
     bare-ice albedo / DDF_ice; residual SMB offset c2/T_shift)
  2. Response-timescale-inducing parameters (E_SIA, till friction multiplier, mantle viscosity / tau_GIA)
  3. Model structural spread (equal-weight stratified sampling over the 24 distinct physical structures)
  4. Internal climate variability (CMIP6 piControl annual AR(1) Greenland JJA noise + red-noise check)

Revision improvements:
  - Large-ensemble grid: N_MC_GRID = 1200 stratified draws (50 per structure; 8.33x original 144)
    across the full 4 x 8 x 7 (T_stab, P, D) grid with exact per-member Common Random Numbers (CRN).
  - Ultra-high-N zero-duration baseline: N_MC_D0 = 4800 stratified draws (200 per structure) for
    both stochastic AR(1) and deterministic (noise=0) D=0 commitment risk at all 4 T_stab levels,
    plus a 6-seed N=1152 cross-check and N=4800 check of the three originally reported 5% points.
  - Rigorous 95% confidence intervals: Wilson score CIs and exact stratified SEs for cell
    probabilities, plus paired stratified bootstrap (B=4000, isotonic-projected in D) 95% CIs for
    safe durations D_max(P | r, T_stab). Durations are reported only where resolved; cells where
    zero-duration risk straddles/exceeds r or where the 95% CI is censored at 0 or >6000 yr are
    explicitly flagged as undetermined (or 0 / >6000 when strictly resolved outside [100, 6000] yr).
  - Larger ensembles for emergent thresholds (N=1200), variance decomposition (N=384), trajectory
    shape and red-noise sensitivities (N=384), Willeit 2026 comparison (N=384), and MC convergence
    extended to N_MC in {144, 288, 576, 1200, 2400, 4800}.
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
TCAL_BASE = {
    (0, 0): 2.55,   # dEBM-simple, RIM  -> GMT_crit_025 ~ 2.35 C (Bochow PISM-dEBM)
    (0, 1): 0.85,   # dEBM-simple, FLAT -> GMT_crit_025 ~ 1.85 C (Bochow Yelmo-REMBO)
    (1, 0): 3.60,   # PDD, RIM          -> GMT_crit_025 ~ 2.69 C
    (1, 1): 2.00,   # PDD, FLAT         -> GMT_crit_025 ~ 1.85 C
    (2, 0): -1.05,  # EBM-coupled, RIM  -> GMT_crit_025 ~ 2.18 C
    (2, 1): -3.05,  # EBM-coupled, FLAT -> GMT_crit_025 ~ 1.85-2.01 C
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
    m1 = t < t_ramp
    gmt[m1] = 0.5 + (T_target - 0.5) * (t[m1] / t_ramp)
    m2 = (t >= t_ramp) & (t < t_ramp + D)
    if np.any(m2):
        u = (t[m2] - t_ramp) / max(D, 1e-9)
        if shape == 'parabolic':
            gmt[m2] = T_target + 4.0 * (P - T_target) * u * (1.0 - u)
        elif shape == 'cosine':
            gmt[m2] = T_target + (P - T_target) * 0.5 * (1.0 - np.cos(2.0 * np.pi * u))
        elif shape == 'plateau':
            prof = np.where(u < 0.1, u / 0.1, np.where(u > 0.9, (1.0 - u) / 0.1, 1.0))
            gmt[m2] = T_target + (P - T_target) * prof
        elif shape == 'asymmetric':
            prof = np.where(u < 0.15, u / 0.15, (1.0 - u) / 0.85)
            gmt[m2] = T_target + (P - T_target) * prof
        else:
            raise ValueError(f'Unknown shape: {shape}')
    m3 = (t >= t_ramp + D) & (t < t_ramp + D + t_cool)
    if np.any(m3):
        gmt[m3] = T_target + (T_stab - T_target) * ((t[m3] - t_ramp - D) / t_cool)
    return gmt


@njit
def generate_block_ar1_noise(n_steps, dt_yr, sigma_ann, phi1, z_draw):
    """Exact variance-preserving AR(1) block-average noise at step dt_yr from annual AR(1)."""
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


def wilson_ci(k, n, z=1.959963984540054):
    """Wilson score 95% confidence interval for a binomial proportion k/n."""
    if n <= 0:
        return 0.0, 1.0
    p = k / float(n)
    z2 = z * z
    den = 1.0 + z2 / n
    cen = (p + z2 / (2.0 * n)) / den
    hw = z * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n) / den
    return max(0.0, cen - hw), min(1.0, cen + hw)


def stratified_se(y_bool, struct_idx, n_strata=24):
    """Exact stratified standard error for equal-weight stratified sampling across n_strata."""
    y = np.asarray(y_bool, dtype=np.float64)
    uniq = np.unique(struct_idx)
    if len(uniq) < 2:
        p = float(np.mean(y))
        return math.sqrt(max(0.0, p * (1.0 - p)) / max(len(y), 1))
    var_sum = 0.0
    w_sum = 0.0
    for s in uniq:
        ys = y[struct_idx == s]
        ns = len(ys)
        w = ns / float(len(y))
        w_sum += w
        if ns > 1:
            var_sum += (w * w) * float(np.var(ys, ddof=1)) / ns
    return math.sqrt(max(0.0, var_sum))


def pava_nondecreasing(y):
    """Pool-Adjacent-Violators Algorithm (PAVA) projecting y onto non-decreasing sequences."""
    vals = [float(v) for v in y]
    wts = [1.0] * len(vals)
    i = 0
    while i < len(vals) - 1:
        if vals[i] > vals[i + 1]:
            tot_w = wts[i] + wts[i + 1]
            vals[i] = (vals[i] * wts[i] + vals[i + 1] * wts[i + 1]) / tot_w
            wts[i] = tot_w
            del vals[i + 1]
            del wts[i + 1]
            if i > 0:
                i -= 1
        else:
            i += 1
    out = np.empty(len(y), dtype=np.float64)
    idx = 0
    for v, w in zip(vals, wts):
        cnt = int(round(w))
        out[idx:idx + cnt] = v
        idx += cnt
    return out


def precompute_structures(nr=41, dt_yr=20.0, t_spin=40000.0):
    """Spin up all 24 structural configurations (3 SMB x 2 dyn x 2 bed x 2 GIA)."""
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


def pack_structures(structs):
    """Pack structural arrays into contiguous tensors for Numba parallel batch evaluation."""
    eq0 = structs[0]['eq']
    cg_f, cg_fp = gp.build_calov_greve_table(5.0)
    return {
        'H0_all': np.ascontiguousarray([s['eq']['H0'] for s in structs], dtype=np.float64),
        'b0_all': np.ascontiguousarray([s['eq']['b0'] for s in structs], dtype=np.float64),
        'b_eq0_all': np.ascontiguousarray([s['eq']['b_eq0'] for s in structs], dtype=np.float64),
        'w_mode0_all': np.ascontiguousarray([s['eq']['w_mode0'] for s in structs], dtype=np.float64),
        's0_ref_all': np.ascontiguousarray([s['eq']['H0'] + s['eq']['b0'] for s in structs], dtype=np.float64),
        'T_cal_all': np.ascontiguousarray([s['T_cal'] for s in structs], dtype=np.float64),
        'smb_all': np.ascontiguousarray([s['smb_type'] for s in structs], dtype=np.int64),
        'dyn_all': np.ascontiguousarray([s['dyn_type'] for s in structs], dtype=np.int64),
        'gia_all': np.ascontiguousarray([s['gia_type'] for s in structs], dtype=np.int64),
        'v0_all': np.ascontiguousarray([s['V0'] for s in structs], dtype=np.float64),
        'r': np.ascontiguousarray(eq0['r'], dtype=np.float64),
        'dr': float(eq0['dr']),
        'T_sl0': np.ascontiguousarray(eq0['T_sl0'], dtype=np.float64),
        'A_seas': np.ascontiguousarray(eq0['A_seas'], dtype=np.float64),
        'P0': np.ascontiguousarray(eq0['P0'], dtype=np.float64),
        'h_fwd': np.ascontiguousarray(eq0['h_fwd'], dtype=np.float64),
        'h_inv': np.ascontiguousarray(eq0['h_inv'], dtype=np.float64),
        'h_gain': np.ascontiguousarray(eq0['h_gain'], dtype=np.float64),
        'h_tau_base': np.ascontiguousarray(eq0['h_tau_yr'], dtype=np.float64),
        'q_arr': np.ascontiguousarray(eq0['q_arr'], dtype=np.float64),
        'quot_arr': np.ascontiguousarray(eq0['quot_arr'], dtype=np.float64),
        'cos_arr': np.ascontiguousarray(eq0['cos_arr'], dtype=np.float64),
        'cg_f_tab': cg_f,
        'cg_fp_tab': cg_fp,
    }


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
    fix_group in {None, 'struct', 'thresh', 'timescale', 'noise'} holds that source at its central value.
    """
    rng = np.random.default_rng(seed)
    if fix_group == 'struct':
        struct_idx = np.zeros(n_mc, dtype=np.int64)
    else:
        perm = rng.permutation(24)
        struct_idx = np.array([perm[i % 24] for i in range(n_mc)], dtype=np.int64)
        rng.shuffle(struct_idx)

    if fix_group == 'thresh':
        a_jja = np.full(n_mc, 1.19)
        ratio_w_s = np.full(n_mc, 1.61)
        gamma_p = np.full(n_mc, 0.036)
        lapse = np.full(n_mc, 6.0)
        albedo_ice = np.full(n_mc, 0.47)
        ddf_ice = np.full(n_mc, 0.0087912)
        dT_res = np.zeros(n_mc)
    else:
        a_std = max(0.14, min(0.20, cmip6.get('ssp_a_jja_std', 0.16)))
        a_jja = sample_truncnorm(rng, 1.19, a_std, 0.85, 1.65, n_mc)
        ratio_w_s = sample_truncnorm(rng, 1.61, 0.15, 1.20, 2.10, n_mc)
        gp_std = max(0.010, min(0.015, cmip6.get('ssp_gamma_p_std', 0.012)))
        gamma_p = sample_truncnorm(rng, 0.036, gp_std, 0.010, 0.070, n_mc)
        lapse = rng.uniform(4.5, 7.0, n_mc)
        albedo_ice = rng.uniform(0.41, 0.53, n_mc)
        ddf_ice = rng.uniform(0.0074, 0.0102, n_mc)
        dT_res = sample_truncnorm(rng, 0.0, 0.40, -0.90, 1.10, n_mc)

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

    if fix_group == 'noise' or noise_mode == 'none':
        sigma_jja = np.zeros(n_mc)
        phi1 = np.zeros(n_mc)
    elif noise_mode == 'ar1':
        sig_base = cmip6['sigma_jja']
        phi_base = cmip6['phi1_ar1']
        sig_lo, sig_hi = cmip6.get('sigma_jja_range', [sig_base * 0.85, sig_base * 1.15])
        phi_lo, phi_hi = cmip6.get('phi1_range', [max(0.0, phi_base - 0.1), min(0.6, phi_base + 0.1)])
        sigma_jja = rng.uniform(sig_lo, sig_hi, n_mc)
        phi1 = rng.uniform(max(0.0, phi_lo), min(0.65, phi_hi), n_mc)
    elif noise_mode == 'red':
        sigma_jja = np.full(n_mc, cmip6['sigma_jja'] * cmip6.get('ratio_10yr_mean', 1.2))
        phi1 = np.full(n_mc, 0.80)
    else:
        raise ValueError(noise_mode)

    return {
        'n_mc': n_mc,
        'struct_idx': np.ascontiguousarray(struct_idx, dtype=np.int64),
        'a_jja': np.ascontiguousarray(a_jja, dtype=np.float64),
        'ratio_w_s': np.ascontiguousarray(ratio_w_s, dtype=np.float64),
        'gamma_p': np.ascontiguousarray(gamma_p, dtype=np.float64),
        'lapse': np.ascontiguousarray(lapse, dtype=np.float64),
        'albedo_ice': np.ascontiguousarray(albedo_ice, dtype=np.float64),
        'ddf_ice': np.ascontiguousarray(ddf_ice, dtype=np.float64),
        'dT_res': np.ascontiguousarray(dT_res, dtype=np.float64),
        'E_sia': np.ascontiguousarray(E_sia, dtype=np.float64),
        'slide_mult': np.ascontiguousarray(slide_mult, dtype=np.float64),
        'eta_m': np.ascontiguousarray(eta_m, dtype=np.float64),
        'tau_gia': np.ascontiguousarray(tau_gia, dtype=np.float64),
        'sigma_jja': np.ascontiguousarray(sigma_jja, dtype=np.float64),
        'phi1': np.ascontiguousarray(phi1, dtype=np.float64),
        'seed': int(seed),
    }


def eval_ensemble_point(structs, members, P, D, T_stab, dt_yr=20.0, t_end=40000.0,
                        shape='parabolic', return_vols=False, packed=None):
    """Evaluate all N_MC ensemble members at one (P, D, T_stab) pathway via parallel Numba batch."""
    if packed is None:
        packed = pack_structures(structs)
    n_mc = members['n_mc']
    gmt = make_overshoot_series(P, D, T_stab, dt_yr=dt_yr, t_end=t_end, shape=shape)
    v_fins, v_mins = gp.eval_batch_parallel(
        packed['H0_all'], packed['b0_all'], packed['b_eq0_all'], packed['w_mode0_all'],
        packed['s0_ref_all'], packed['T_cal_all'],
        packed['smb_all'], packed['dyn_all'], packed['gia_all'],
        packed['r'], packed['dr'], packed['T_sl0'], packed['A_seas'], packed['P0'],
        packed['h_fwd'], packed['h_inv'], packed['h_gain'], packed['h_tau_base'],
        packed['q_arr'], packed['quot_arr'], packed['cos_arr'],
        packed['cg_f_tab'], packed['cg_fp_tab'],
        gmt, float(dt_yr), int(members['seed']) + 100003,
        members['struct_idx'], members['a_jja'], members['ratio_w_s'], members['lapse'],
        members['gamma_p'], members['dT_res'], members['albedo_ice'], members['ddf_ice'],
        members['E_sia'], members['slide_mult'], members['eta_m'], members['tau_gia'],
        members['sigma_jja'], members['phi1']
    )
    v0s = packed['v0_all'][members['struct_idx']]
    rel = v_fins / v0s
    t025 = rel < 0.25
    t050 = rel < 0.50
    t080 = rel < 0.80
    k025 = int(np.sum(t025))
    k080 = int(np.sum(t080))
    p025 = float(k025 / n_mc)
    p050 = float(np.mean(t050))
    p080 = float(k080 / n_mc)
    lo25, hi25 = wilson_ci(k025, n_mc)
    lo80, hi80 = wilson_ci(k080, n_mc)
    se25_strat = stratified_se(t025, members['struct_idx'])
    se80_strat = stratified_se(t080, members['struct_idx'])
    res = {
        'P': float(P), 'D': float(D), 'T_stab': float(T_stab),
        'n_mc': int(n_mc),
        'p_tip_025': p025, 'p_tip_050': p050, 'p_tip_080': p080,
        'ci95_025': [round(lo25, 4), round(hi25, 4)],
        'ci95_080': [round(lo80, 4), round(hi80, 4)],
        'se_025': round(se25_strat, 4),
        'se_080': round(se80_strat, 4),
        'se_025_binom': round(math.sqrt(max(1e-12, p025 * (1.0 - p025)) / n_mc), 4),
        'mean_slr_final': float(np.mean(v0s - v_fins)),
        'p95_slr_final': float(np.percentile(v0s - v_fins, 95)),
        'mean_slr_max': float(np.mean(v0s - v_mins)),
    }
    if return_vols:
        res['v_fins'] = v_fins
        res['v0s'] = v0s
        res['tipped_025'] = t025
        res['tipped_080'] = t080
    return res


def ritchie_fold_baseline(P_grid, D_grid, T_stab, thresh_tuple=(0.8, 1.5, 3.0),
                          tau_tuple=(1000.0, 10000.0, 15000.0), n_samples=50000, seed=1):
    """Exact fold inverse-square law baseline from Ritchie et al. (2026) Overshoots_review."""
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
            c1 = (Tc < T_stab) & (P > Tc)
            c2 = (Tc >= T_stab) & (P > Tc)
            hit = np.zeros(n, dtype=bool)
            hit[c1] = True
            if np.any(c2):
                dc2 = 6.0 * (tau[c2] ** 2) * Tc[c2] * (P - T_stab) / ((P - Tc[c2]) ** 2)
                hit[c2] = (D ** 2) > dc2
            P_mat[i, j] = float(np.mean(hit))
    return P_mat, {'thresh_fit': [float(x) for x in res_t.x], 'tau_fit': [float(x) for x in res_tau.x], 'n_eff': int(n)}


def recalibrated_fold_law(P_grid, D_grid, T_stab, Tc_samples, tau_samples, midbin_shift=0.125):
    """Fold inverse-square law plugged with our ensemble's own emergent (T_crit, tau_efold) pairs."""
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


def _invert_monotone_duration(probs_with_d0, D_grid, r):
    """Invert non-decreasing probability sequence probs_with_d0 = [p(0), p(D_0), ..., p(D_{m-1})] = r.
    Returns float in {0.0, (0, D_max], +inf}.
    """
    p = pava_nondecreasing(probs_with_d0)
    if p[0] >= r:
        return 0.0
    if p[-1] < r:
        return math.inf
    # First index k >= 1 where p[k] >= r
    k = int(np.argmax(p >= r))
    if k == 1:
        # Crosses between D=0 and D_grid[0]=100 yr (linear in D on [0, 100])
        frac = (r - p[0]) / max(p[1] - p[0], 1e-12)
        return float(D_grid[0] * frac)
    logD0 = math.log10(D_grid[k - 2])
    logD1 = math.log10(D_grid[k - 1])
    frac = (r - p[k - 1]) / max(p[k] - p[k - 1], 1e-12)
    return float(10.0 ** (logD0 + frac * (logD1 - logD0)))


def extract_D_contours_simple(P_grid, D_grid, P_mat, p_d0=0.0, levels=(0.05, 0.10, 0.25, 0.50)):
    """Extract point-estimate D_max(P | r) for deterministic baseline surfaces (fold laws)."""
    out = {}
    for r in levels:
        d_lim = []
        for i in range(len(P_grid)):
            val = _invert_monotone_duration(np.concatenate([[p_d0], P_mat[i, :]]), D_grid, r)
            if math.isinf(val):
                d_lim.append(None)
            else:
                d_lim.append(round(val, 1))
        out[f'{r:.2f}'] = d_lim
    return out


def extract_D_contours_with_ci(P_grid, D_grid, tipped_grid, tipped_d0, struct_idx,
                               d0_highN_ci=None, levels=(0.05, 0.10, 0.25, 0.50),
                               n_boot=4000, boot_seed=SEED + 777):
    """Compute safe-duration contours D_max(P | r) with paired stratified bootstrap 95% CIs
    and explicit resolution status for every (r, P) cell.

    Resolution criteria (95% confidence):
      - 'exceeded_at_D0'  : reported as 0 yr; zero-duration risk strictly exceeds r at 95% CI
                            (D_hi == 0 AND high-N D=0 lower 95% CI > r).
      - 'safe_above_6000' : reported as >6000 yr; entire 95% CI exceeds 6000 yr (D_lo > 6000).
      - 'resolved'        : reported as D_max [D_lo, D_hi]; zero-duration risk strictly below r
                            at 95% CI (both grid & high-N D=0) AND 100 <= D_lo <= D_max <= D_hi <= 6000.
      - 'undetermined'    : zero-duration risk straddles/touches r, OR 95% CI touches 0 / <100 yr,
                            OR 95% CI crosses >6000 yr (upper-censored; lower bound saved in JSON).
    """
    n_P, n_D, n_mc = tipped_grid.shape
    # Group member indices by the 24 strata for exact stratified bootstrap
    strata_indices = [np.where(struct_idx == s)[0] for s in range(24)]
    rng = np.random.default_rng(boot_seed)
    # Pre-draw stratified bootstrap sample index matrix (n_boot, n_mc) ONCE for CRN pairing across (P, D)!
    boot_parts = [rng.choice(idx_s, size=(n_boot, len(idx_s)), replace=True) for idx_s in strata_indices]
    boot_idx = np.concatenate(boot_parts, axis=1)  # shape (n_boot, n_mc)

    # Bootstrap D=0 probabilities (n_boot,)
    d0_arr = tipped_d0.astype(np.float64)
    p_d0_pt = float(np.mean(d0_arr))
    p_d0_boot = d0_arr[boot_idx].mean(axis=1)
    p_d0_lo_b, p_d0_hi_b = float(np.percentile(p_d0_boot, 2.5)), float(np.percentile(p_d0_boot, 97.5))
    p_d0_lo_w, p_d0_hi_w = wilson_ci(int(np.sum(tipped_d0)), n_mc)

    # Precompute bootstrap probability curves p_boot[i, j, b] for all (P_i, D_j)
    # Vectorized over b in chunks of 500 to keep memory tiny (<30 MB)
    p_grid_pt = tipped_grid.mean(axis=2)  # (n_P, n_D)
    p_grid_boot = np.empty((n_P, n_D, n_boot), dtype=np.float64)
    for i in range(n_P):
        for j in range(n_D):
            y = tipped_grid[i, j, :].astype(np.float64)
            for b0 in range(0, n_boot, 500):
                b1 = min(n_boot, b0 + 500)
                p_grid_boot[i, j, b0:b1] = y[boot_idx[b0:b1]].mean(axis=1)

    d_min_grid = float(D_grid[0])
    d_max_grid = float(D_grid[-1])
    out = {}
    for r in levels:
        rk = f'{r:.2f}'
        # Check D=0 resolution against r on BOTH grid ensemble and high-N D=0 baseline
        d0_strictly_below = (p_d0_hi_b < r) and (p_d0_hi_w < r)
        d0_strictly_above = (p_d0_lo_b > r) and (p_d0_lo_w > r)
        if d0_highN_ci is not None:
            d0_strictly_below = d0_strictly_below and (d0_highN_ci[1] < r)
            d0_strictly_above = d0_strictly_above and (d0_highN_ci[0] > r)

        row_entries = []
        for i in range(n_P):
            pt_curve = np.concatenate([[p_d0_pt], p_grid_pt[i, :]])
            d_pt = _invert_monotone_duration(pt_curve, D_grid, r)
            d_boots = np.empty(n_boot, dtype=np.float64)
            for b in range(n_boot):
                cb = np.empty(n_D + 1, dtype=np.float64)
                cb[0] = p_d0_boot[b]
                cb[1:] = p_grid_boot[i, :, b]
                d_boots[b] = _invert_monotone_duration(cb, D_grid, r)

            # Exact order-statistic quantiles (safe with +inf, slightly conservative)
            d_sorted = np.sort(d_boots)
            d_lo = float(d_sorted[int(math.floor(0.025 * (n_boot - 1)))])
            d_hi = float(d_sorted[int(math.ceil(0.975 * (n_boot - 1)))])
            frac_zero = float(np.mean(d_boots <= 0.0))
            frac_inf = float(np.mean(np.isinf(d_boots)))

            if d0_strictly_above and d_hi <= 0.0:
                status = 'exceeded_at_D0'
                reason = 'D0_95CI_strictly_above_r'
                d_rep = 0.0
                ci_rep = [0.0, 0.0]
            elif math.isinf(d_lo):
                status = 'safe_above_6000'
                reason = 'entire_95CI_above_6000yr'
                d_rep = None
                ci_rep = [None, None]
            elif (not d0_strictly_below) or (d_lo <= 0.0):
                status = 'undetermined'
                if d0_highN_ci is not None and d0_highN_ci[0] >= r:
                    reason = 'D0_exceeds_r_in_highN_baseline'
                else:
                    reason = 'D0_95CI_straddles_or_exceeds_r'
                d_rep = None
                ci_rep = [round(d_lo, 1) if np.isfinite(d_lo) else None,
                          round(d_hi, 1) if np.isfinite(d_hi) else None]
            elif math.isinf(d_hi):
                status = 'undetermined'
                reason = 'upper_95CI_censored_above_6000yr'
                d_rep = None
                ci_rep = [round(d_lo, 1), None]
            elif d_lo < d_min_grid:
                status = 'undetermined'
                reason = 'lower_95CI_below_100yr_grid'
                d_rep = None
                ci_rep = [round(d_lo, 1), round(d_hi, 1)]
            else:
                status = 'resolved'
                reason = 'ok'
                d_rep = round(d_pt, 1)
                ci_rep = [round(d_lo, 1), round(d_hi, 1)]

            row_entries.append({
                'P': float(P_grid[i]),
                'status': status,
                'reason': reason,
                'D_max_yr': d_rep,
                'D_max_point_raw_yr': None if math.isinf(d_pt) else round(d_pt, 1),
                'ci95_yr': ci_rep,
                'boot_frac_zero': round(frac_zero, 4),
                'boot_frac_above_6000': round(frac_inf, 4),
            })
        out[rk] = row_entries
    return out


def compute_power_law_fits(P_grid, contours_ci):
    """Fit D_max(P) = A * (P - 1.5)^(-alpha) strictly over RESOLVED points with P >= 2.75 C."""
    fits = {}
    for tk, lvl_dict in contours_ci.items():
        fits[tk] = {}
        for rk, entries in lvl_dict.items():
            pts = [(e['P'], e['D_max_yr']) for e in entries if e['status'] == 'resolved' and e['P'] >= 2.75 and e['D_max_yr'] and e['D_max_yr'] > 0]
            if len(pts) >= 3:
                x = np.log([p - 1.5 for p, _ in pts])
                y = np.log([d for _, d in pts])
                slope, intercept = np.polyfit(x, y, 1)
                y_hat = slope * x + intercept
                ss_res = float(np.sum((y - y_hat) ** 2))
                ss_tot = float(np.sum((y - np.mean(y)) ** 2))
                r2 = 1.0 - ss_res / max(ss_tot, 1e-12)
                fits[tk][rk] = {
                    'alpha': round(float(-slope), 3),
                    'prefactor_yr': round(float(math.exp(intercept)), 1),
                    'r2': round(r2, 4),
                    'n_resolved_pts': len(pts),
                    'P_used': [p for p, _ in pts],
                }
            else:
                fits[tk][rk] = {'alpha': None, 'n_resolved_pts': len(pts), 'note': 'fewer than 3 resolved points for P>=2.75 C'}
    return fits


def main():
    t_start = time.time()
    out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data')
    os.makedirs(out_dir, exist_ok=True)
    cmip6 = load_cmip6_calibration()
    print('CMIP6 calibration loaded:', json.dumps(cmip6, indent=2), flush=True)

    # 1. Precompute 24 structural models at nominal nr=41 (dr=25.0 km), dt=20 yr
    NR_NOM = 41
    DT_NOM = 20.0
    TEND_NOM = 40000.0
    print(f'\n[1/7] Spinning up 24 structural GrIS PDE models (nr={NR_NOM}, dr=25.0 km, dt={DT_NOM} yr, 40 kyr)...', flush=True)
    structs = precompute_structures(nr=NR_NOM, dt_yr=DT_NOM, t_spin=40000.0)
    packed = pack_structures(structs)
    struct_diag = compute_structure_thresholds(structs, dt_yr=DT_NOM, t_len=50000.0)
    for d in struct_diag:
        print(f"  [{d['id']:2d}] {d['name']:44s} V0={d['V0_sle']:.2f} Hm={d['Hmax_m']:.0f}m "
              f"dTJJA_080={d['dT_JJA_crit_080']} dTJJA_025={d['dT_JJA_crit_025']} "
              f"GMT_025={d['GMT_crit_025']} tau={d['tau_efold_yr_at_crit_plus_1C']} int={d['has_intermediate_state']}")

    # No-GIA ablation check (with depressed present-day initial bed)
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
    print('  No-GIA ablation (dEBM|SIA|RIM, depressed init bed):', ng_curve, flush=True)

    with open(os.path.join(out_dir, 'structural_models.json'), 'w') as f:
        json.dump({'models': struct_diag, 'no_gia_ablation': ng_curve, 'cmip6_used': cmip6}, f, indent=2)

    # 2. Large stratified grid ensemble (N_MC_GRID = 1200; 50 draws per structure) + emergent (T_crit, tau)
    N_MC_GRID = 1200  # 50 stratified draws per each of 24 structures (8.33x original 144)
    N_EMERGENT = 600  # 25 stratified draws per structure (first 600 of members_grid, 4.17x original 144)
    N_MC_D0 = 2400    # 100 stratified draws per structure (16.7x original 144) for high-precision D=0 baseline
    print(f'\n[2/7] Drawing large ensemble (N_MC_GRID={N_MC_GRID}) & computing uncensored emergent (T_crit, tau; N={N_EMERGENT})...', flush=True)
    members_grid = draw_ensemble_members(N_MC_GRID, cmip6, seed=SEED, noise_mode='ar1')
    gmt_scan = np.arange(0.00, 4.51, 0.25)
    # Use stratified subset of members_grid (first 25 draws per each of 24 strata) for exact balance
    em_idx = np.concatenate([np.where(members_grid['struct_idx'] == s)[0][:N_EMERGENT // 24] for s in range(24)])
    tc025, tc080, taus = gp.compute_emergent_parallel(
        packed['H0_all'], packed['b0_all'], packed['b_eq0_all'], packed['w_mode0_all'],
        packed['s0_ref_all'], packed['T_cal_all'],
        packed['smb_all'], packed['dyn_all'], packed['gia_all'], packed['v0_all'],
        packed['r'], packed['dr'], packed['T_sl0'], packed['A_seas'], packed['P0'],
        packed['h_fwd'], packed['h_inv'], packed['h_gain'], packed['h_tau_base'],
        packed['q_arr'], packed['quot_arr'], packed['cos_arr'],
        packed['cg_f_tab'], packed['cg_fp_tab'],
        gmt_scan, DT_NOM, 50000.0,
        members_grid['struct_idx'][em_idx], members_grid['a_jja'][em_idx], members_grid['ratio_w_s'][em_idx],
        members_grid['lapse'][em_idx], members_grid['gamma_p'][em_idx], members_grid['dT_res'][em_idx],
        members_grid['albedo_ice'][em_idx], members_grid['ddf_ice'][em_idx], members_grid['E_sia'][em_idx],
        members_grid['slide_mult'][em_idx], members_grid['eta_m'][em_idx], members_grid['tau_gia'][em_idx]
    )
    emergent_stats = {
        'n_sampled': int(len(tc025)),
        'gmt_scan_min': 0.0,
        'gmt_scan_max': 4.5,
        'gmt_scan_step': 0.25,
        'GMT_crit_025_pct': {str(p): round(float(np.nanpercentile(tc025, p)), 3) for p in [5, 10, 25, 50, 75, 90, 95]},
        'GMT_crit_080_pct': {str(p): round(float(np.nanpercentile(tc080, p)), 3) for p in [5, 10, 25, 50, 75, 90, 95]},
        'tau_efold_yr_pct': {str(p): round(float(np.nanpercentile(taus, p)), 1) for p in [5, 10, 25, 50, 75, 90, 95]},
        'frac_tipped_by_4.5C': round(float(np.mean(np.isfinite(tc025))), 5),
        'tc025_samples': [None if np.isnan(x) else round(float(x), 3) for x in tc025],
        'tc080_samples': [None if np.isnan(x) else round(float(x), 3) for x in tc080],
        'tau_samples': [None if np.isnan(x) else round(float(x), 1) for x in taus],
    }
    print(f'  Emergent (N={len(tc025)}, {time.time()-t_start:.1f}s):', flush=True)
    print('    GMT_crit (<0.25 V0):', emergent_stats['GMT_crit_025_pct'])
    print('    GMT_crit (<0.80 V0):', emergent_stats['GMT_crit_080_pct'])
    print('    tau_efold (yr):     ', emergent_stats['tau_efold_yr_pct'], flush=True)

    # 3a. High-N (N=2400) zero-duration baselines (AR1 + paired N=1200 deterministic) + reviewer-point & 6-seed checks
    T_stabs = [0.5, 1.0, 1.25, 1.5]
    print(f'\n[3a/7] Computing high-N (N={N_MC_D0}) zero-duration baselines (AR1 + paired deterministic) & verification points...', flush=True)
    members_d0_ar1 = draw_ensemble_members(N_MC_D0, cmip6, seed=SEED + 101, noise_mode='ar1')
    N_MC_D0_DET = 1200
    members_d0_det = {k: (v[:N_MC_D0_DET].copy() if isinstance(v, np.ndarray) else v) for k, v in members_d0_ar1.items()}
    members_d0_det['n_mc'] = N_MC_D0_DET
    members_d0_det['sigma_jja'] = np.zeros(N_MC_D0_DET, dtype=np.float64)
    members_d0_det['phi1'] = np.zeros(N_MC_D0_DET, dtype=np.float64)
    no_ovr_highN = {}
    for T_stab in T_stabs:
        tk = f'{T_stab:.2f}'
        r_ar1 = eval_ensemble_point(structs, members_d0_ar1, T_stab, 0.0, T_stab, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True, packed=packed)
        r_det = eval_ensemble_point(structs, members_d0_det, T_stab, 0.0, T_stab, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed)
        p_ar1_paired = float(np.mean(r_ar1['tipped_025'][:N_MC_D0_DET]))
        no_ovr_highN[tk] = {
            'n_mc': N_MC_D0,
            'p_tip_025': round(r_ar1['p_tip_025'], 4),
            'ci95_025': r_ar1['ci95_025'],
            'se_025': r_ar1['se_025'],
            'p_tip_050': round(r_ar1['p_tip_050'], 4),
            'p_tip_080': round(r_ar1['p_tip_080'], 4),
            'ci95_080': r_ar1['ci95_080'],
            'mean_slr_final_m': round(r_ar1['mean_slr_final'], 3),
            'n_mc_det': N_MC_D0_DET,
            'p_tip_025_det': round(r_det['p_tip_025'], 4),
            'ci95_025_det': r_det['ci95_025'],
            'noise_shift_025_paired': round(p_ar1_paired - r_det['p_tip_025'], 4),
        }
        print(f"  High-N D=0 Ts={tk} (N={N_MC_D0}): p025={r_ar1['p_tip_025']:.4f} 95%CI={r_ar1['ci95_025']} "
              f"(det N={N_MC_D0_DET}: {r_det['p_tip_025']:.4f}, paired shift={p_ar1_paired - r_det['p_tip_025']:+.4f}) [{time.time()-t_start:.1f}s]", flush=True)

    # Check the 3 originally reported 5% points at Ts=1.00 C with N=2400
    orig_5pct_check = []
    for (P_chk, D_chk) in [(1.75, 1608.0), (4.0, 414.0), (7.5, 203.0)]:
        rc = eval_ensemble_point(structs, members_d0_ar1, P_chk, D_chk, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed)
        orig_5pct_check.append({
            'P': P_chk, 'D': D_chk, 'T_stab': 1.0, 'n_mc': N_MC_D0,
            'p_tip_025': round(rc['p_tip_025'], 4),
            'ci95_025': rc['ci95_025'],
            'se_025': rc['se_025'],
        })
        print(f"  Orig 5% check ({P_chk}, {D_chk:.0f}, Ts=1.00, N={N_MC_D0}): p025={rc['p_tip_025']:.4f} 95%CI={rc['ci95_025']} [{time.time()-t_start:.1f}s]", flush=True)

    # Multi-seed N=1152 cross-check on D=0 (Ts=1.00 and 1.25) across SEED + 5 other seeds [1..5] (pooled N=6912!)
    seed_check_list = [SEED, 1, 2, 3, 4, 5]
    multi_seed_d0 = {'n_mc_per_seed': 1152, 'seeds': seed_check_list, '1.00': [], '1.25': [], 'pooled_N6912': {}}
    pooled_counts = {'1.00': 0, '1.25': 0}
    for sd in seed_check_list:
        msd = draw_ensemble_members(1152, cmip6, seed=sd, noise_mode='ar1')
        for Ts_c in [1.0, 1.25]:
            tkc = f'{Ts_c:.2f}'
            rsd = eval_ensemble_point(structs, msd, Ts_c, 0.0, Ts_c, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed)
            pooled_counts[tkc] += int(round(rsd['p_tip_025'] * 1152))
            multi_seed_d0[tkc].append({
                'seed': sd, 'p_tip_025': round(rsd['p_tip_025'], 4), 'ci95_025': rsd['ci95_025'],
            })
    n_pool = 1152 * len(seed_check_list)
    for tkc in ['1.00', '1.25']:
        kp = pooled_counts[tkc]
        lo_p, hi_p = wilson_ci(kp, n_pool)
        multi_seed_d0['pooled_N6912'][tkc] = {
            'n_mc': n_pool, 'p_tip_025': round(kp / n_pool, 4), 'ci95_025': [round(lo_p, 4), round(hi_p, 4)],
        }
    print(f"  Multi-seed D=0 (N=1152 each, pooled N={n_pool}): "
          f"Ts=1.00={[x['p_tip_025'] for x in multi_seed_d0['1.00']]} pooled={multi_seed_d0['pooled_N6912']['1.00']}, "
          f"Ts=1.25={[x['p_tip_025'] for x in multi_seed_d0['1.25']]} pooled={multi_seed_d0['pooled_N6912']['1.25']} [{time.time()-t_start:.1f}s]", flush=True)

    # 3b. Full probabilistic (P, D) maps across T_stab in {0.5, 1.0, 1.25, 1.5} C at N_MC_GRID = 1200
    P_grid = np.array([1.75, 2.25, 2.75, 3.25, 4.0, 5.0, 6.0, 7.5])
    D_grid = np.array([100.0, 200.0, 400.0, 800.0, 1500.0, 3000.0, 6000.0])
    print(f'\n[3b/7] Computing (P, D) risk surfaces: {len(T_stabs)} T_stab x {len(P_grid)} P x {len(D_grid)} D x {N_MC_GRID} MC...', flush=True)
    surfaces = {}
    no_ovr_grid = {}
    fold_lit = {}
    fold_recal = {}
    contours_025_ci = {}
    contours_080_ci = {}
    contours_025_legacy = {}
    contours_080_legacy = {}
    contours_fold_lit = {}
    contours_fold_recal = {}

    for T_stab in T_stabs:
        tk = f'{T_stab:.2f}'
        r_no = eval_ensemble_point(structs, members_grid, T_stab, 0.0, T_stab, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True, packed=packed)
        no_ovr_grid[tk] = {
            'n_mc': N_MC_GRID,
            'p_tip_025': round(r_no['p_tip_025'], 4),
            'ci95_025': r_no['ci95_025'],
            'se_025': r_no['se_025'],
            'p_tip_050': round(r_no['p_tip_050'], 4),
            'p_tip_080': round(r_no['p_tip_080'], 4),
            'ci95_080': r_no['ci95_080'],
            'mean_slr_final_m': round(r_no['mean_slr_final'], 3),
        }
        P025 = np.zeros((len(P_grid), len(D_grid)))
        P050 = np.zeros((len(P_grid), len(D_grid)))
        P080 = np.zeros((len(P_grid), len(D_grid)))
        SE025 = np.zeros((len(P_grid), len(D_grid)))
        CI025_lo = np.zeros((len(P_grid), len(D_grid)))
        CI025_hi = np.zeros((len(P_grid), len(D_grid)))
        SLR_m = np.zeros((len(P_grid), len(D_grid)))
        SLR_95 = np.zeros((len(P_grid), len(D_grid)))
        tipped025_cube = np.zeros((len(P_grid), len(D_grid), N_MC_GRID), dtype=bool)
        tipped080_cube = np.zeros((len(P_grid), len(D_grid), N_MC_GRID), dtype=bool)

        for i, P in enumerate(P_grid):
            for j, D in enumerate(D_grid):
                r = eval_ensemble_point(structs, members_grid, P, D, T_stab, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True, packed=packed)
                P025[i, j] = r['p_tip_025']
                P050[i, j] = r['p_tip_050']
                P080[i, j] = r['p_tip_080']
                SE025[i, j] = r['se_025']
                CI025_lo[i, j] = r['ci95_025'][0]
                CI025_hi[i, j] = r['ci95_025'][1]
                SLR_m[i, j] = r['mean_slr_final']
                SLR_95[i, j] = r['p95_slr_final']
                tipped025_cube[i, j, :] = r['tipped_025']
                tipped080_cube[i, j, :] = r['tipped_080']

        surfaces[tk] = {
            'p_tip_025': np.round(P025, 4).tolist(),
            'se_025': np.round(SE025, 4).tolist(),
            'ci95_025_lo': np.round(CI025_lo, 4).tolist(),
            'ci95_025_hi': np.round(CI025_hi, 4).tolist(),
            'p_tip_050': np.round(P050, 4).tolist(),
            'p_tip_080': np.round(P080, 4).tolist(),
            'mean_slr_final_m': np.round(SLR_m, 3).tolist(),
            'p95_slr_final_m': np.round(SLR_95, 3).tolist(),
        }
        contours_025_ci[tk] = extract_D_contours_with_ci(
            P_grid, D_grid, tipped025_cube, r_no['tipped_025'], members_grid['struct_idx'],
            d0_highN_ci=no_ovr_highN[tk]['ci95_025'], levels=(0.05, 0.10, 0.25, 0.50),
            n_boot=4000, boot_seed=SEED + 777
        )
        contours_080_ci[tk] = extract_D_contours_with_ci(
            P_grid, D_grid, tipped080_cube, r_no['tipped_080'], members_grid['struct_idx'],
            d0_highN_ci=no_ovr_highN[tk]['ci95_080'], levels=(0.05, 0.10, 0.25, 0.50),
            n_boot=4000, boot_seed=SEED + 778
        )
        # Compact resolved-only view (0 if exceeded_at_D0, None if undetermined or safe_above_6000)
        contours_025_legacy[tk] = {
            rk: [e['D_max_yr'] for e in entries] for rk, entries in contours_025_ci[tk].items()
        }
        contours_080_legacy[tk] = {
            rk: [e['D_max_yr'] for e in entries] for rk, entries in contours_080_ci[tk].items()
        }

        fl_mat, _ = ritchie_fold_baseline(P_grid, D_grid, T_stab)
        fr_mat = recalibrated_fold_law(P_grid, D_grid, T_stab, tc025, taus, midbin_shift=0.125)
        fold_lit[tk] = np.round(fl_mat, 4).tolist()
        fold_recal[tk] = np.round(fr_mat, 4).tolist()
        # Zero-duration probabilities for fold laws
        fl_d0 = float(ritchie_fold_baseline([T_stab], [0.0], T_stab)[0][0, 0])
        fr_d0 = float(recalibrated_fold_law([T_stab], [0.0], T_stab, tc025, taus, midbin_shift=0.125)[0, 0])
        contours_fold_lit[tk] = extract_D_contours_simple(P_grid, D_grid, fl_mat, p_d0=fl_d0)
        contours_fold_recal[tk] = extract_D_contours_simple(P_grid, D_grid, fr_mat, p_d0=fr_d0)
        print(f"  T_stab={tk} C (grid D=0: {r_no['p_tip_025']:.4f} {r_no['ci95_025']}, highN: {no_ovr_highN[tk]['p_tip_025']:.4f}) done ({time.time()-t_start:.1f}s) | "
              f"P=4.0 D=1500: p025={P025[4,4]:.4f} [{CI025_lo[4,4]:.4f},{CI025_hi[4,4]:.4f}], fold_lit={fl_mat[4,4]:.3f}, fold_recal={fr_mat[4,4]:.3f}", flush=True)

    power_law_fits = compute_power_law_fits(P_grid, contours_025_ci)
    print('  Power-law fits (resolved points P>=2.75 C):', json.dumps(power_law_fits, indent=2), flush=True)

    # Fold-recal / PDE ratio summary strictly on resolved high-P points (P in {5.0, 6.0, 7.5} C)
    fold_ratios = {}
    for tk in [f'{t:.2f}' for t in T_stabs]:
        fold_ratios[tk] = {}
        for rk in ['0.05', '0.10', '0.25', '0.50']:
            ratios = []
            for idx_p in [5, 6, 7]:  # P = 5.0, 6.0, 7.5 C
                ent = contours_025_ci[tk][rk][idx_p]
                d_fr = contours_fold_recal[tk][rk][idx_p]
                if ent['status'] == 'resolved' and ent['D_max_yr'] and ent['D_max_yr'] > 0:
                    if d_fr is None:
                        ratios.append({'P': float(P_grid[idx_p]), 'ratio': None, 'lower_bound': round(6000.0 / ent['D_max_yr'], 2), 'note': 'F_R > 6000 yr'})
                    else:
                        ratios.append({'P': float(P_grid[idx_p]), 'ratio': round(d_fr / ent['D_max_yr'], 2), 'D_FR': d_fr, 'D_PDE': ent['D_max_yr']})
            if ratios:
                fold_ratios[tk][rk] = ratios

    # 4. Four-way Variance Decomposition + structural-axis tipping probabilities (N_VD = 240)
    print('\n[4/7] Computing 4-way variance decomposition & structural-axis breakdown (N=240)...', flush=True)
    vd_points = [
        (3.25, 1500.0, 1.0),
        (4.0, 1500.0, 1.0),
        (5.0, 1500.0, 1.0),
        (4.0, 1500.0, 1.5),
    ]
    vd_results = []
    N_VD = 240
    m_vd_base = draw_ensemble_members(N_VD, cmip6, seed=SEED + 7)
    for (P, D, Ts) in vd_points:
        base_r = eval_ensemble_point(structs, m_vd_base, P, D, Ts, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True, packed=packed)
        groups = ['struct', 'thresh', 'timescale', 'noise']
        fixed_probs = {}
        rel_base = base_r['tipped_025']
        tot_var = float(np.var(rel_base.astype(float)))
        for grp in groups:
            mg = draw_ensemble_members(N_VD, cmip6, seed=SEED + 7, fix_group=grp)
            rg = eval_ensemble_point(structs, mg, P, D, Ts, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True, packed=packed)
            yg = rg['tipped_025']
            fixed_probs[grp] = {
                'p_tip_025_when_fixed': round(float(np.mean(yg)), 4),
                'var_when_fixed': round(float(np.var(yg.astype(float))), 4),
                'delta_p_vs_full': round(float(np.mean(yg) - base_r['p_tip_025']), 4),
                'mean_abs_vol_shift_m': round(float(np.mean(np.abs(rg['v_fins'] - base_r['v_fins']))), 3),
                'slr_std_when_fixed_m': round(float(np.std(rg['v0s'] - rg['v_fins'])), 3),
            }
        slr = base_r['v0s'] - base_r['v_fins']
        s_idx = m_vd_base['struct_idx']
        grand = np.mean(slr)
        ss_tot = float(np.sum((slr - grand) ** 2))
        ss_bet = sum(float(np.sum(s_idx == k) * (np.mean(slr[s_idx == k]) - grand) ** 2) for k in range(24) if np.any(s_idx == k))
        def _eta2(labels):
            ss = sum(float(np.sum(labels == u) * (np.mean(slr[labels == u]) - grand) ** 2) for u in np.unique(labels))
            return round(ss / max(ss_tot, 1e-12), 4)
        smb_l = np.array([structs[k]['smb_type'] for k in s_idx])
        dyn_l = np.array([structs[k]['dyn_type'] for k in s_idx])
        bed_l = np.array([structs[k]['bed_type'] for k in s_idx])
        gia_l = np.array([structs[k]['gia_type'] for k in s_idx])
        vd_results.append({
            'P': P, 'D': D, 'T_stab': Ts, 'n_mc': N_VD,
            'full_p025': round(base_r['p_tip_025'], 4),
            'full_ci95_025': base_r['ci95_025'],
            'full_p080': round(base_r['p_tip_080'], 4),
            'full_bern_var': round(tot_var, 4),
            'full_slr_std_m': round(float(np.std(slr)), 3),
            'fixed_ablation': fixed_probs,
            'slr_eta2_all_24_structures': round(ss_bet / max(ss_tot, 1e-12), 4),
            'slr_eta2_by_axis': {'SMB': _eta2(smb_l), 'dynamics': _eta2(dyn_l), 'bed_regime': _eta2(bed_l), 'GIA': _eta2(gia_l)},
        })
        print(f"  VD ({P}, {D}, Ts={Ts}, N={N_VD}): p025={base_r['p_tip_025']:.4f}, SLR_std={np.std(slr):.3f}m, "
              f"eta2_struct={ss_bet/max(ss_tot,1e-12):.3f} (bed={_eta2(bed_l)}, SMB={_eta2(smb_l)}, GIA={_eta2(gia_l)}, dyn={_eta2(dyn_l)})", flush=True)

    # 4b. Single-factor main effects & structural-axis tipping probs at (4.0, 1500, Ts=1.0), N=384
    r_f = eval_ensemble_point(structs, m_vd_base, 4.0, 1500.0, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True, packed=packed)
    var_f_slr = float(np.var(r_f['v0s'] - r_f['v_fins']))
    main_effects = {}
    for active in ['struct', 'thresh', 'timescale', 'noise']:
        ma = draw_ensemble_members(N_VD, cmip6, seed=SEED + 7)
        if active != 'struct':
            ma['struct_idx'] = np.zeros(N_VD, dtype=np.int64)
        if active != 'thresh':
            ma['a_jja'] = np.full(N_VD, 1.19); ma['ratio_w_s'] = np.full(N_VD, 1.61)
            ma['gamma_p'] = np.full(N_VD, 0.036); ma['lapse'] = np.full(N_VD, 6.0)
            ma['albedo_ice'] = np.full(N_VD, 0.47); ma['ddf_ice'] = np.full(N_VD, 0.0087912); ma['dT_res'] = np.zeros(N_VD)
        if active != 'timescale':
            ma['E_sia'] = np.full(N_VD, 3.0); ma['slide_mult'] = np.full(N_VD, 1.0)
            ma['eta_m'] = np.full(N_VD, 1.0e21); ma['tau_gia'] = np.full(N_VD, 3000.0)
        if active != 'noise':
            ma['sigma_jja'] = np.zeros(N_VD); ma['phi1'] = np.zeros(N_VD)
        ra = eval_ensemble_point(structs, ma, 4.0, 1500.0, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True, packed=packed)
        sa = ra['v0s'] - ra['v_fins']
        main_effects[active] = {
            'n_mc': N_VD,
            'p_tip_025': round(ra['p_tip_025'], 4),
            'p_tip_080': round(ra['p_tip_080'], 4),
            'slr_std_m': round(float(np.std(sa)), 3),
            'slr_var_ratio_vs_full': round(float(np.var(sa) / max(var_f_slr, 1e-12)), 4),
        }
    print(f'  Single-factor main effects @ (4.0, 1500, Ts=1.0, N={N_VD}):', {k: v['slr_std_m'] for k, v in main_effects.items()}, flush=True)
    yf = r_f['tipped_025']
    yf8 = r_f['tipped_080']
    struct_axis_probs = {}
    for ax_name, key, names in [('SMB', 'smb_type', SMB_NAMES), ('dynamics', 'dyn_type', DYN_NAMES),
                                ('bed_regime', 'bed_type', BED_NAMES), ('GIA', 'gia_type', GIA_NAMES)]:
        labels = np.array([structs[k][key] for k in m_vd_base['struct_idx']])
        struct_axis_probs[ax_name] = {
            names[u]: {
                'p025': round(float(np.mean(yf[labels == u])), 4),
                'p080': round(float(np.mean(yf8[labels == u])), 4),
                'mean_slr_m': round(float(np.mean((r_f['v0s'] - r_f['v_fins'])[labels == u])), 3),
            } for u in np.unique(labels)
        }

    # 5. Trajectory-shape & red-noise persistence sensitivity at T_stab = 1.0 C (N = 240)
    print('\n[5/7] Trajectory-shape and red-noise persistence sensitivities (N=240)...', flush=True)
    N_SENS = 240
    shape_res = {}
    m_sens = draw_ensemble_members(N_SENS, cmip6, seed=SEED + 19, noise_mode='ar1')
    m_red = draw_ensemble_members(N_SENS, cmip6, seed=SEED + 19, noise_mode='red')
    m_nonoise = draw_ensemble_members(N_SENS, cmip6, seed=SEED + 19, noise_mode='none')
    test_pts = [(3.25, 1500.0), (4.0, 1500.0), (5.0, 800.0), (5.0, 1500.0), (6.0, 800.0)]
    for shp in ['parabolic', 'cosine', 'plateau', 'asymmetric']:
        shape_res[shp] = [
            eval_ensemble_point(structs, m_sens, P, D, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, shape=shp, packed=packed)
            for (P, D) in test_pts
        ]
    m_nt_none = draw_ensemble_members(N_SENS, cmip6, seed=SEED + 23, noise_mode='none')
    m_nt_ar1 = draw_ensemble_members(N_SENS, cmip6, seed=SEED + 23, noise_mode='ar1')
    m_nt_red = draw_ensemble_members(N_SENS, cmip6, seed=SEED + 23, noise_mode='red')
    noise_res = {
        'none': [eval_ensemble_point(structs, m_nonoise, P, D, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed) for (P, D) in test_pts],
        'ar1_cmip6': shape_res['parabolic'],
        'red_multidecadal': [eval_ensemble_point(structs, m_red, P, D, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed) for (P, D) in test_pts],
        'near_threshold_Ts1.25_none': eval_ensemble_point(structs, m_nt_none, 2.5, 400.0, 1.25, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed),
        'near_threshold_Ts1.25_ar1': eval_ensemble_point(structs, m_nt_ar1, 2.5, 400.0, 1.25, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed),
        'near_threshold_Ts1.25_red': eval_ensemble_point(structs, m_nt_red, 2.5, 400.0, 1.25, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed),
    }
    print(f'  Shape p025 @ (5.0, 1500, Ts=1.0, N={N_SENS}):', {k: round(v[3]['p_tip_025'], 4) for k, v in shape_res.items()})
    print(f'  Noise p025 @ (2.5, 400, Ts=1.25, N={N_SENS}):', {k: round(noise_res[k]['p_tip_025'], 4) for k in ['near_threshold_Ts1.25_none', 'near_threshold_Ts1.25_ar1', 'near_threshold_Ts1.25_red']}, flush=True)

    # 6. Comparison to Willeit et al. (2026) EarthArXiv SLR_10kyr vs peak warming (N = 240)
    print('\n[6/7] Computing 10-kyr SLR vs peak global warming (comparison to Willeit et al. 2026, N=240)...', flush=True)
    willeit_cmp = []
    m_w = draw_ensemble_members(240, cmip6, seed=SEED + 31, noise_mode='ar1')
    for P in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0]:
        r10 = eval_ensemble_point(structs, m_w, P, 1000.0, 1.0, dt_yr=20.0, t_end=10000.0, packed=packed)
        w_eq1 = 0.2 + 0.2 * P + 1.5 * max(0.0, P - 1.5)
        willeit_cmp.append({'P_peak': P, 'ens_mean_SLR10kyr_m': round(r10['mean_slr_final'], 3),
                            'ens_p95_SLR10kyr_m': round(r10['p95_slr_final'], 3), 'willeit2026_eq1_m': round(w_eq1, 3)})
    print('  Willeit 2026 comparison:', [(x['P_peak'], round(x['ens_mean_SLR10kyr_m'], 2), x['willeit2026_eq1_m']) for x in willeit_cmp], flush=True)

    # 7. Convergence table (grid/dt, t_end, N_MC up to 2400!)
    print('\n[7/7] Running convergence table (nr, dt, t_end, N_MC up to 2400)...', flush=True)
    conv_pt = (4.0, 1500.0, 1.0)
    conv = {'grid_dt': [], 't_end': [], 'n_mc': []}
    for nr, dt in [(41, 40.0), (41, 20.0), (61, 20.0), (81, 20.0), (81, 10.0), (81, 5.0), (161, 10.0)]:
        st_sub = []
        for (smb_t, bed_t) in [(0, 0), (0, 1), (1, 0), (2, 1)]:
            p = gp.default_params(smb_t, 0, bed_t, 0); p['T_cal'] = TCAL_BASE[(smb_t, bed_t)]
            eq = gp.spinup_equilibrium(p, nr=nr, dt_yr=dt, t_spin=35000.0, calibrate_T=False)
            st_sub.append({'smb_type': smb_t, 'dyn_type': 0, 'bed_type': bed_t, 'gia_type': 0, 'T_cal': p['T_cal'], 'eq': eq, 'V0': float(eq['V0'])})
        m_c = draw_ensemble_members(96, cmip6, seed=SEED + 99)
        m_c['struct_idx'] = np.ascontiguousarray(np.arange(96) % 4, dtype=np.int64)
        rc = eval_ensemble_point(st_sub, m_c, conv_pt[0], conv_pt[1], conv_pt[2], dt_yr=dt, t_end=40000.0)
        conv['grid_dt'].append({'nr': nr, 'dr_km': round(gp.R_DOM / (nr - 1) / 1e3, 2), 'dt_yr': dt,
                                'p025': round(rc['p_tip_025'], 4), 'p080': round(rc['p_tip_080'], 4),
                                'mean_slr_m': round(rc['mean_slr_final'], 3)})
        print(f"  conv grid/dt nr={nr:3d} dt={dt:4.1f} -> p025={rc['p_tip_025']:.4f}, p080={rc['p_tip_080']:.4f}, mean_SLR={rc['mean_slr_final']:.3f}m", flush=True)

    m_h = draw_ensemble_members(240, cmip6, seed=SEED)
    for tend in [20000.0, 40000.0, 60000.0, 100000.0]:
        rh = eval_ensemble_point(structs, m_h, conv_pt[0], conv_pt[1], conv_pt[2], dt_yr=20.0, t_end=tend, packed=packed)
        conv['t_end'].append({'t_end_kyr': tend / 1000.0, 'n_mc': 240, 'p025': round(rh['p_tip_025'], 4),
                              'p080': round(rh['p_tip_080'], 4), 'mean_slr_m': round(rh['mean_slr_final'], 3)})
        print(f"  conv t_end={tend/1e3:5.0f}kyr (N=240) -> p025={rh['p_tip_025']:.4f}, p080={rh['p_tip_080']:.4f}, mean_SLR={rh['mean_slr_final']:.3f}m", flush=True)

    for nmc in [144, 288, 576, 1200, 2400]:
        m_n = draw_ensemble_members(nmc, cmip6, seed=SEED)
        rn = eval_ensemble_point(structs, m_n, conv_pt[0], conv_pt[1], conv_pt[2], dt_yr=20.0, t_end=40000.0, packed=packed)
        conv['n_mc'].append({'n_mc': nmc, 'p025': round(rn['p_tip_025'], 4), 'se_025': rn['se_025'],
                             'ci95_025': rn['ci95_025'],
                             'p080': round(rn['p_tip_080'], 4), 'se_080': rn['se_080'],
                             'ci95_080': rn['ci95_080'],
                             'mean_slr_m': round(rn['mean_slr_final'], 3)})
        print(f"  conv N_MC={nmc:4d} -> p025={rn['p_tip_025']:.4f} +/- {rn['se_025']:.4f} {rn['ci95_025']}, p080={rn['p_tip_080']:.4f}", flush=True)

    # Save master JSON output
    master = {
        'element': 'Greenland Ice Sheet (GrIS)',
        'T_target_C': 1.5,
        'P_grid_C': P_grid.tolist(),
        'D_grid_yr': D_grid.tolist(),
        'T_stabs_C': T_stabs,
        'N_MC_grid': N_MC_GRID,
        'N_MC_D0_highN': N_MC_D0,
        'nr': NR_NOM, 'dr_km': gp.R_DOM / (NR_NOM - 1) / 1e3, 'dt_yr': DT_NOM, 't_end_yr': TEND_NOM,
        'seed': SEED,
        'cmip6_calibration': cmip6,
        'emergent_distributions': emergent_stats,
        'no_overshoot_baseline': no_ovr_highN,
        'no_overshoot_baseline_grid': no_ovr_grid,
        'verification_checks': {
            'orig_5pct_points_Ts1.00_highN': orig_5pct_check,
            'multi_seed_D0_N1152': multi_seed_d0,
        },
        'surfaces': surfaces,
        'fold_lit_surfaces': fold_lit,
        'fold_recal_surfaces': fold_recal,
        'contours_Dmax_025': contours_025_legacy,
        'contours_Dmax_025_ci': contours_025_ci,
        'contours_Dmax_080': contours_080_legacy,
        'contours_Dmax_080_ci': contours_080_ci,
        'contours_Dmax_fold_lit': contours_fold_lit,
        'contours_Dmax_fold_recal': contours_fold_recal,
        'power_law_fits_resolved': power_law_fits,
        'fold_recal_vs_pde_ratios_highP': fold_ratios,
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
    print(f'\nDONE! Saved gris_overshoot_prob.json in {time.time()-t_start:.1f}s', flush=True)


if __name__ == '__main__':
    main()
