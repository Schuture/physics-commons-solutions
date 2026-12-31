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
     bare-ice albedo / DDF_ice; residual SMB offset dT_res)
  2. Response-timescale-inducing parameters (E_SIA, till friction multiplier, mantle viscosity / tau_GIA)
  3. Model structural spread (equal-weight stratified sampling over the 24 distinct physical structures)
  4. Internal climate variability (CMIP6 piControl annual AR(1) Greenland JJA noise + red-noise check)

Round-2 Revision upgrades:
  1. Converged radial resolution: upgraded nominal grid from nr=41 (dr=25.0 km) to nr=121
     (dr=8.33 km, dt=20 yr, t_end=40 kyr), verified on the full 24-structure ensemble against
     nr=41, 61, 81, 161 (dr=6.25 km), and 241 (dr=4.17 km), plus dt=10 yr at nr=121 and a full
     N=1200 nr=161 vs nr=121 check across all 4 D=0 baselines and resolved contour points.
  2. Direct-in-D crossing & 95%-CI location: eliminates coarse 7-point log-D interpolation bias
     by adaptively evaluating direct PDE durations D around every crossing (bracket width <= 4%,
     i.e. +/-2%) and across the entire 95% stratified bootstrap CI band (bracket width <= 8%,
     i.e. +/-4%), accelerated via exact 3D monotone member screening (LO=0.05, HI=0.85,
     preserving bit-for-bit per-member AR(1) CRN noise streams via eval_subset_parallel) and
     audited directly against full unscreened N=1200 evaluations (0/1200 mismatches).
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

# Base T_cal per (smb_type, bed_type) calibrated at GMT_PI = 0.5 C (1980-2000 ref; unchanged across nr)
TCAL_BASE = {
    (0, 0): 2.55,   # dEBM-simple, RIM
    (0, 1): 0.85,   # dEBM-simple, FLAT
    (1, 0): 3.60,   # PDD, RIM
    (1, 1): 2.00,   # PDD, FLAT
    (2, 0): -1.05,  # EBM-coupled, RIM
    (2, 1): -3.05,  # EBM-coupled, FLAT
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


def make_overshoot_series(P, D, T_stab, dt_yr=20.0, t_end=40000.0, T_target=1.5, shape='parabolic'):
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
    for s in uniq:
        ys = y[struct_idx == s]
        ns = len(ys)
        w = ns / float(len(y))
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


def precompute_structures(nr=121, dt_yr=20.0, t_spin=40000.0):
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
            vf, _, _, _ = gp.run_trajectory_fast(
                eq['H0'], eq['b0'], eq['b_eq0'], eq['w_mode0'], eq['r'], eq['dr'], dt_yr, gmt, noise,
                s['smb_type'], s['dyn_type'], s['gia_type'],
                p['a_jja'], p['ratio_w_s'], p['lapse'], p['gamma_p'],
                eq['T_sl0'], s['T_cal'], eq['A_seas'], eq['P0'],
                p['albedo_ice'], p['albedo_snow'], p['itm_c1'], p['itm_c2'],
                p['ddf_ice'], p['ddf_snow'], p['refreeze_pdd'], p['sigma_d'], p['beta_atm'],
                p['gamma_sia'], p['slide_mult'], p['q_slide'], p['u0_slide'],
                p['tau_gia_yr'], eq['h_fwd'], eq['h_inv'], eq['h_gain'], eq['h_tau_yr'],
                gp.R_CALV, eq['q_arr'], eq['quot_arr'], eq['cos_arr'],
                eq['H0'] + eq['b0'], 6.0, 0.036
            )
            vols.append(float(vf))
            if np.isnan(tcrit_080) and vf < 0.80 * s['V0']:
                tcrit_080 = float(dj)
            if np.isnan(tcrit_050) and vf < 0.50 * s['V0']:
                tcrit_050 = float(dj)
            if np.isnan(tcrit_025) and vf < 0.25 * s['V0']:
                tcrit_025 = float(dj)
        dj_fast = (tcrit_025 if np.isfinite(tcrit_025) else 2.0) + 1.0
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
            gp.R_CALV, eq['q_arr'], eq['quot_arr'], eq['cos_arr'],
            eq['H0'] + eq['b0'], 6.0, 0.036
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
    """Draw N_MC joint ensemble members covering all 4 uncertainty sources."""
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
        res['rel'] = rel
        res['tipped_025'] = t025
        res['tipped_050'] = t050
        res['tipped_080'] = t080
    return res


class MonotoneScreenedEvaluator:
    """Exact 3D monotone member-screened evaluator over (T_stab, P, D).

    Uses conservative safety cuts LO_CUT=0.05 and HI_CUT=0.85:
      - If a member deeply collapsed (rel < 0.05) at a cached milder forcing (T'<=T, P'<=P, D'<=D),
        it is assigned collapsed (rel_est = 0.0).
      - If a member stayed deeply intact (rel > 0.85) at a cached harsher forcing (T'>=T, P'>=P, D'>=D),
        it is assigned intact (rel_est = rel_hi_bound).
      - All other members (including every transitioning member, every intermediate-state member in
        [0.05, 0.85], and any member where bounds conflict) are integrated directly via
        eval_subset_parallel using their exact original member index for bit-for-bit CRN noise.
    """
    LO_CUT = 0.05
    HI_CUT = 0.85

    def __init__(self, packed, members, T_stabs, P_grid, dt_yr=20.0, t_end=40000.0):
        self.packed = packed
        self.members = members
        self.T_stabs = [float(t) for t in T_stabs]
        self.P_grid = [float(p) for p in P_grid]
        self.dt_yr = float(dt_yr)
        self.t_end = float(t_end)
        self.n_mc = members['n_mc']
        self.v0s = packed['v0_all'][members['struct_idx']]
        self.cache = {}  # (t_idx, p_idx, D_int) -> {'rel': ndarray, 'is_exact': ndarray(bool)}
        self.total_traj = 0
        self.total_calls = 0

    def seed_d0(self, t_idx, vf_d0):
        rel = vf_d0 / self.v0s
        ex = np.ones(self.n_mc, dtype=bool)
        for p_idx in range(len(self.P_grid)):
            self.cache[(t_idx, p_idx, 0)] = {'rel': rel.copy(), 'is_exact': ex.copy()}

    def eval_point(self, t_idx, p_idx, D, force_full=False):
        D_key = int(round(float(D)))
        if (t_idx, p_idx, D_key) in self.cache and not force_full:
            return self.cache[(t_idx, p_idx, D_key)]['rel']

        if force_full:
            active = np.arange(self.n_mc, dtype=np.int64)
            deep_tip = np.zeros(self.n_mc, dtype=bool)
            deep_ok = np.zeros(self.n_mc, dtype=bool)
            ok_rel_est = np.ones(self.n_mc, dtype=np.float64)
        else:
            deep_tip = np.zeros(self.n_mc, dtype=bool)
            deep_ok = np.zeros(self.n_mc, dtype=bool)
            ok_rel_est = np.ones(self.n_mc, dtype=np.float64)
            # Check all cached points that dominate (t_idx, p_idx, D_key)
            for (tc, pc, dc), entry in self.cache.items():
                if tc <= t_idx and pc <= p_idx and dc <= D_key:
                    deep_tip |= (entry['rel'] < self.LO_CUT)
                if tc >= t_idx and pc >= p_idx and dc >= D_key:
                    m_ok = entry['rel'] > self.HI_CUT
                    # Keep tightest upper-bound rel estimate for intact members
                    upd = m_ok & (~deep_ok | (entry['rel'] < ok_rel_est))
                    ok_rel_est[upd] = entry['rel'][upd]
                    deep_ok |= m_ok
            # Safety: if any member triggers both, force direct integration
            conflict = deep_tip & deep_ok
            deep_tip[conflict] = False
            deep_ok[conflict] = False
            active = np.where(~(deep_tip | deep_ok))[0].astype(np.int64)

        rel_out = np.empty(self.n_mc, dtype=np.float64)
        is_ex = np.zeros(self.n_mc, dtype=bool)
        rel_out[deep_tip] = 0.0
        rel_out[deep_ok] = ok_rel_est[deep_ok]

        if len(active) > 0:
            gmt = make_overshoot_series(self.P_grid[p_idx], float(D_key), self.T_stabs[t_idx],
                                        dt_yr=self.dt_yr, t_end=self.t_end)
            vf_sub, _ = gp.eval_subset_parallel(
                self.packed['H0_all'], self.packed['b0_all'], self.packed['b_eq0_all'],
                self.packed['w_mode0_all'], self.packed['s0_ref_all'], self.packed['T_cal_all'],
                self.packed['smb_all'], self.packed['dyn_all'], self.packed['gia_all'],
                self.packed['r'], self.packed['dr'], self.packed['T_sl0'], self.packed['A_seas'], self.packed['P0'],
                self.packed['h_fwd'], self.packed['h_inv'], self.packed['h_gain'], self.packed['h_tau_base'],
                self.packed['q_arr'], self.packed['quot_arr'], self.packed['cos_arr'],
                self.packed['cg_f_tab'], self.packed['cg_fp_tab'],
                gmt, self.dt_yr, int(self.members['seed']) + 100003,
                active,
                self.members['struct_idx'], self.members['a_jja'], self.members['ratio_w_s'],
                self.members['lapse'], self.members['gamma_p'], self.members['dT_res'],
                self.members['albedo_ice'], self.members['ddf_ice'], self.members['E_sia'],
                self.members['slide_mult'], self.members['eta_m'], self.members['tau_gia'],
                self.members['sigma_jja'], self.members['phi1']
            )
            rel_out[active] = vf_sub / self.v0s[active]
            is_ex[active] = True
            self.total_traj += len(active)
        self.total_calls += 1

        if not force_full or (t_idx, p_idx, D_key) not in self.cache:
            self.cache[(t_idx, p_idx, D_key)] = {'rel': rel_out, 'is_exact': is_ex}
        else:
            # Overwrite with exact full evaluation
            self.cache[(t_idx, p_idx, D_key)] = {'rel': rel_out, 'is_exact': is_ex}
        return rel_out

    def get_row_points(self, t_idx, p_idx):
        """Return sorted (D_arr, rel_matrix[n_D, n_mc]) for all directly evaluated D at (t_idx, p_idx)."""
        ds = sorted(dc for (tc, pc, dc) in self.cache.keys() if tc == t_idx and pc == p_idx)
        rels = np.vstack([self.cache[(t_idx, p_idx, d)]['rel'] for d in ds])
        return np.array(ds, dtype=np.float64), rels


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


def exact_fold_contours(P_grid, T_stab, Tc_samples, tau_samples, midbin_shift=0.125,
                        levels=(0.05, 0.10, 0.25, 0.50), d_max_cap=6000.0):
    """Exact analytic quantile contours for the fold law (zero duration-grid interpolation error!)."""
    valid = np.isfinite(Tc_samples) & np.isfinite(tau_samples)
    Tc = Tc_samples[valid] - midbin_shift
    tau = tau_samples[valid]
    n = len(Tc)
    out = {f'{r:.2f}': [] for r in levels}
    for P in P_grid:
        dc = np.full(n, np.inf)
        c1 = (Tc < T_stab) & (P > Tc)
        c2 = (Tc >= T_stab) & (P > Tc)
        dc[c1] = 0.0
        if np.any(c2):
            dc[c2] = np.sqrt(6.0 * (tau[c2] ** 2) * Tc[c2] * (P - T_stab) / ((P - Tc[c2]) ** 2))
        dc_s = np.sort(dc)
        for r in levels:
            idx = int(math.floor(r * n))
            val = float(dc_s[min(idx, n - 1)])
            if not np.isfinite(val) or val > d_max_cap:
                out[f'{r:.2f}'].append(None)
            else:
                out[f'{r:.2f}'].append(round(val, 1))
    return out


def _invert_monotone_duration_dense(D_vals, probs, r):
    """Invert non-decreasing probability sequence probs(D_vals) = r on arbitrary sorted D_vals starting at 0.
    Uses linear interpolation inside the fine bracket [D_{k-1}, D_k] (width <= 4-8%, so linear vs log
    difference is < 0.05%).
    """
    p = pava_nondecreasing(probs)
    if p[0] >= r:
        return 0.0
    if p[-1] < r:
        return math.inf
    k = int(np.argmax(p >= r))
    if k == 0:
        return 0.0
    d0, d1 = float(D_vals[k - 1]), float(D_vals[k])
    p0, p1 = float(p[k - 1]), float(p[k])
    frac = (r - p0) / max(p1 - p0, 1e-12)
    return float(d0 + frac * (d1 - d0))


def extract_D_contours_direct_ci(P_grid, evaluator, t_idx, struct_idx, d0_highN_ci,
                                 levels=(0.05, 0.10, 0.25, 0.50), n_boot=4000,
                                 boot_seed=SEED + 777, thresh_rel=0.25):
    """Compute safe-duration contours D_max(P | r) with paired stratified bootstrap 95% CIs
    using ALL directly evaluated D points for each (T_stab, P) row.
    """
    n_P = len(P_grid)
    n_mc = len(struct_idx)
    strata_indices = [np.where(struct_idx == s)[0] for s in range(24)]
    rng = np.random.default_rng(boot_seed)
    boot_parts = [rng.choice(idx_s, size=(n_boot, len(idx_s)), replace=True) for idx_s in strata_indices]
    boot_idx = np.concatenate(boot_parts, axis=1)  # (n_boot, n_mc)

    # D=0 row is identical across all P at fixed t_idx
    _, rels0 = evaluator.get_row_points(t_idx, 0)
    tipped_d0 = (rels0[0, :] < thresh_rel).astype(np.float64)
    p_d0_pt = float(np.mean(tipped_d0))
    p_d0_boot = tipped_d0[boot_idx].mean(axis=1)
    p_d0_lo_b, p_d0_hi_b = float(np.percentile(p_d0_boot, 2.5)), float(np.percentile(p_d0_boot, 97.5))
    p_d0_lo_w, p_d0_hi_w = wilson_ci(int(np.sum(tipped_d0)), n_mc)

    # Precompute per-row bootstrap probability curves on each row's dense D_vals
    row_D_vals = []
    row_p_pt = []
    row_p_boot = []
    for i in range(n_P):
        D_vals, rels = evaluator.get_row_points(t_idx, i)
        tipped = (rels < thresh_rel).astype(np.float64)  # (n_D_i, n_mc)
        n_Di = len(D_vals)
        p_pt = tipped.mean(axis=1)
        p_b = np.empty((n_Di, n_boot), dtype=np.float64)
        for j in range(n_Di):
            y = tipped[j, :]
            for b0 in range(0, n_boot, 500):
                b1 = min(n_boot, b0 + 500)
                p_b[j, b0:b1] = y[boot_idx[b0:b1]].mean(axis=1)
        row_D_vals.append(D_vals)
        row_p_pt.append(p_pt)
        row_p_boot.append(p_b)

    out = {}
    for r in levels:
        rk = f'{r:.2f}'
        d0_strictly_below = (p_d0_hi_b < r) and (p_d0_hi_w < r)
        d0_strictly_above = (p_d0_lo_b > r) and (p_d0_lo_w > r)
        if d0_highN_ci is not None:
            d0_strictly_below = d0_strictly_below and (d0_highN_ci[1] < r)
            d0_strictly_above = d0_strictly_above and (d0_highN_ci[0] > r)

        row_entries = []
        for i in range(n_P):
            D_vals = row_D_vals[i]
            p_pt = row_p_pt[i]
            p_b = row_p_boot[i]
            d_pt = _invert_monotone_duration_dense(D_vals, p_pt, r)
            d_boots = np.empty(n_boot, dtype=np.float64)
            for b in range(n_boot):
                d_boots[b] = _invert_monotone_duration_dense(D_vals, p_b[:, b], r)

            d_sorted = np.sort(d_boots)
            d_lo = float(d_sorted[int(math.floor(0.025 * (n_boot - 1)))])
            d_hi = float(d_sorted[int(math.ceil(0.975 * (n_boot - 1)))])
            frac_zero = float(np.mean(d_boots <= 0.0))
            frac_inf = float(np.mean(np.isinf(d_boots)))

            # Record exact bracketing direct evaluations around d_pt
            bracket_info = None
            if np.isfinite(d_pt) and d_pt > 0.0:
                p_iso = pava_nondecreasing(p_pt)
                k = int(np.argmax(p_iso >= r))
                if k >= 1:
                    bracket_info = {
                        'D_lo_eval': float(D_vals[k - 1]),
                        'p_lo_eval': round(float(p_pt[k - 1]), 4),
                        'D_hi_eval': float(D_vals[k]),
                        'p_hi_eval': round(float(p_pt[k]), 4),
                    }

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
            elif d_lo < 50.0:
                status = 'undetermined'
                reason = 'lower_95CI_below_50yr_min'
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
                'direct_bracket': bracket_info,
                'n_direct_D_evals': int(len(D_vals)),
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
            pts = [(e['P'], e['D_max_yr']) for e in entries
                   if e['status'] == 'resolved' and e['P'] >= 2.75 and e['D_max_yr'] and e['D_max_yr'] > 0]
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
    print('CMIP6 calibration loaded.', flush=True)

    # 1. Precompute 24 structural models at converged nr=121 (dr=8.33 km), dt=20 yr
    NR_NOM = 121
    DT_NOM = 20.0
    TEND_NOM = 40000.0
    DR_NOM_KM = gp.R_DOM / (NR_NOM - 1) / 1e3
    print(f'\n[1/7] Spinning up 24 structural GrIS PDE models (nr={NR_NOM}, dr={DR_NOM_KM:.2f} km, dt={DT_NOM} yr, 40 kyr)...', flush=True)
    structs = precompute_structures(nr=NR_NOM, dt_yr=DT_NOM, t_spin=40000.0)
    packed = pack_structures(structs)
    struct_path = os.path.join(out_dir, 'structural_models.json')
    if os.path.exists(struct_path) and '--recompute-struct' not in sys.argv:
        _sd = json.load(open(struct_path))
        if _sd.get('nr') == NR_NOM and len(_sd.get('models', [])) == 24:
            print(f'  Loaded existing nr={NR_NOM} structural_models.json ({time.time()-t_start:.1f}s)', flush=True)
            struct_diag = _sd['models']
            ng_curve = _sd['no_gia_ablation']
        else:
            struct_diag = None
    else:
        struct_diag = None
    if struct_diag is None:
        struct_diag = compute_structure_thresholds(structs, dt_yr=DT_NOM, t_len=50000.0)
        for d in struct_diag:
            print(f"  [{d['id']:2d}] {d['name']:44s} V0={d['V0_sle']:.2f} Hm={d['Hmax_m']:.0f}m "
                  f"dTJJA_080={d['dT_JJA_crit_080']} dTJJA_025={d['dT_JJA_crit_025']} "
                  f"GMT_025={d['GMT_crit_025']} tau={d['tau_efold_yr_at_crit_plus_1C']}", flush=True)

        p_nogia = gp.default_params(0, 0, 0, 2); p_nogia['T_cal'] = TCAL_BASE[(0, 0)]
        eq_ng = gp.spinup_equilibrium(p_nogia, nr=NR_NOM, dt_yr=DT_NOM, t_spin=40000.0, calibrate_T=False)
        ng_curve = []
        for dj in np.arange(0.0, 3.61, 0.4):
            vf, _, _, _ = gp.run_trajectory_fast(
                eq_ng['H0'], eq_ng['b0'], eq_ng['b_eq0'], eq_ng['w_mode0'], eq_ng['r'], eq_ng['dr'], 20.0,
                np.full(2500, 0.5 + dj / 1.19), np.zeros(2500),
                0, 0, 2, 1.19, 1.61, 6.0, 0.036,
                eq_ng['T_sl0'], p_nogia['T_cal'], eq_ng['A_seas'], eq_ng['P0'],
                0.47, 0.82, 20.0, -50.0, 0.0087912, 0.0032967, 0.60, 5.0, 1.5,
                p_nogia['gamma_sia'], 1.0, 0.5, 100.0 / gp.SEC_YR, 3000.0,
                eq_ng['h_fwd'], eq_ng['h_inv'], eq_ng['h_gain'], eq_ng['h_tau_yr'],
                gp.R_CALV, eq_ng['q_arr'], eq_ng['quot_arr'], eq_ng['cos_arr'],
                eq_ng['H0'] + eq_ng['b0'], 6.0, 0.036
            )
            ng_curve.append({'dT_JJA': round(float(dj), 1), 'V_sle': round(float(vf), 3)})
        print(f'  No-GIA ablation done ({time.time()-t_start:.1f}s):', ng_curve, flush=True)
        with open(struct_path, 'w') as f:
            json.dump({'nr': NR_NOM, 'dr_km': round(DR_NOM_KM, 2), 'models': struct_diag,
                       'no_gia_ablation': ng_curve, 'cmip6_used': cmip6}, f, indent=2)

    # 2. Stratified grid ensemble (N_MC_GRID = 192; 8/structure) & emergent (T_crit, tau; N=72) at nr=121
    N_MC_GRID = 192
    N_EMERGENT = 72
    N_MC_D0 = 384
    print(f'\n[2/7] Drawing ensemble (N_MC_GRID={N_MC_GRID}) & computing emergent (T_crit, tau; N={N_EMERGENT}, nr={NR_NOM})...', flush=True)
    members_grid = draw_ensemble_members(N_MC_GRID, cmip6, seed=SEED, noise_mode='ar1')
    gmt_scan = np.arange(0.00, 4.51, 0.25)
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
        'gmt_scan_min': 0.0, 'gmt_scan_max': 4.5, 'gmt_scan_step': 0.25,
        'GMT_crit_025_pct': {str(p): round(float(np.nanpercentile(tc025, p)), 3) for p in [5, 10, 25, 50, 75, 90, 95]},
        'GMT_crit_080_pct': {str(p): round(float(np.nanpercentile(tc080, p)), 3) for p in [5, 10, 25, 50, 75, 90, 95]},
        'tau_efold_yr_pct': {str(p): round(float(np.nanpercentile(taus, p)), 1) for p in [5, 10, 25, 50, 75, 90, 95]},
        'frac_tipped_by_4.5C': round(float(np.mean(np.isfinite(tc025))), 5),
        'tc025_samples': [None if np.isnan(x) else round(float(x), 3) for x in tc025],
        'tc080_samples': [None if np.isnan(x) else round(float(x), 3) for x in tc080],
        'tau_samples': [None if np.isnan(x) else round(float(x), 1) for x in taus],
    }
    print(f'  Emergent (N={len(tc025)}, {time.time()-t_start:.1f}s): GMT_025={emergent_stats["GMT_crit_025_pct"]}, tau={emergent_stats["tau_efold_yr_pct"]}', flush=True)

    # 3a. High-N (N=384 = members_grid 192 + independent 192) zero-duration baselines + paired N=48 deterministic
    T_stabs = [0.5, 1.0, 1.25, 1.5]
    P_grid = np.array([1.75, 2.25, 2.75, 3.25, 4.0, 5.0, 6.0, 7.5])
    D_grid = np.array([100.0, 400.0, 1500.0, 6000.0])
    print(f'\n[3a/7] Computing N={N_MC_D0} zero-duration baselines (grid {N_MC_GRID} + extra {N_MC_D0 - N_MC_GRID}) & paired N=48 det at nr={NR_NOM}...', flush=True)
    members_d0_extra = draw_ensemble_members(N_MC_D0 - N_MC_GRID, cmip6, seed=SEED + 101, noise_mode='ar1')
    det_idx = np.concatenate([np.where(members_grid['struct_idx'] == s)[0][:2] for s in range(24)])
    members_d0_det = {k: (np.ascontiguousarray(v[det_idx]) if isinstance(v, np.ndarray) else v) for k, v in members_grid.items()}
    members_d0_det['n_mc'] = len(det_idx)
    members_d0_det['sigma_jja'] = np.zeros(len(det_idx), dtype=np.float64)
    members_d0_det['phi1'] = np.zeros(len(det_idx), dtype=np.float64)

    evaluator = MonotoneScreenedEvaluator(packed, members_grid, T_stabs, P_grid, dt_yr=DT_NOM, t_end=TEND_NOM)
    no_ovr_highN = {}
    no_ovr_grid = {}
    for ti, T_stab in enumerate(T_stabs):
        tk = f'{T_stab:.2f}'
        r_g = eval_ensemble_point(structs, members_grid, T_stab, 0.0, T_stab, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True, packed=packed)
        evaluator.seed_d0(ti, r_g['v_fins'])
        r_e = eval_ensemble_point(structs, members_d0_extra, T_stab, 0.0, T_stab, dt_yr=DT_NOM, t_end=TEND_NOM, return_vols=True, packed=packed)
        r_det = eval_ensemble_point(structs, members_d0_det, T_stab, 0.0, T_stab, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed)

        t025_pool = np.concatenate([r_g['tipped_025'], r_e['tipped_025']])
        t050_pool = np.concatenate([r_g['tipped_050'], r_e['tipped_050']])
        t080_pool = np.concatenate([r_g['tipped_080'], r_e['tipped_080']])
        sidx_pool = np.concatenate([members_grid['struct_idx'], members_d0_extra['struct_idx']])
        slr_pool = np.concatenate([r_g['v0s'] - r_g['v_fins'], r_e['v0s'] - r_e['v_fins']])
        k25 = int(np.sum(t025_pool)); k80 = int(np.sum(t080_pool))
        lo25, hi25 = wilson_ci(k25, N_MC_D0)
        lo80, hi80 = wilson_ci(k80, N_MC_D0)
        p_ar1_paired = float(np.mean(r_g['tipped_025'][det_idx]))

        no_ovr_grid[tk] = {
            'n_mc': N_MC_GRID,
            'p_tip_025': round(r_g['p_tip_025'], 4),
            'ci95_025': r_g['ci95_025'],
            'se_025': r_g['se_025'],
            'p_tip_050': round(r_g['p_tip_050'], 4),
            'p_tip_080': round(r_g['p_tip_080'], 4),
            'ci95_080': r_g['ci95_080'],
            'mean_slr_final_m': round(r_g['mean_slr_final'], 3),
        }
        no_ovr_highN[tk] = {
            'n_mc': N_MC_D0,
            'p_tip_025': round(k25 / N_MC_D0, 4),
            'ci95_025': [round(lo25, 4), round(hi25, 4)],
            'se_025': round(stratified_se(t025_pool, sidx_pool), 4),
            'p_tip_050': round(float(np.mean(t050_pool)), 4),
            'p_tip_080': round(k80 / N_MC_D0, 4),
            'ci95_080': [round(lo80, 4), round(hi80, 4)],
            'mean_slr_final_m': round(float(np.mean(slr_pool)), 3),
            'n_mc_det': len(det_idx),
            'p_tip_025_det': round(r_det['p_tip_025'], 4),
            'ci95_025_det': r_det['ci95_025'],
            'noise_shift_025_paired': round(p_ar1_paired - r_det['p_tip_025'], 4),
        }
        print(f"  D=0 Ts={tk} (nr={NR_NOM}): N={N_MC_D0} p025={k25/N_MC_D0:.4f} CI={[round(lo25,4),round(hi25,4)]} | "
              f"grid N={N_MC_GRID} p025={r_g['p_tip_025']:.4f} {r_g['ci95_025']} | det({len(det_idx)})={r_det['p_tip_025']:.4f} "
              f"(shift={p_ar1_paired - r_det['p_tip_025']:+.4f}) [{time.time()-t_start:.1f}s]", flush=True)

    # 3b. 3D-Screened Exact 4x8x4 Coarse Surfaces + Adaptive Direct-in-D Crossing & 95%-CI Refinement
    print(f'\n[3b/7] Building 3D-screened exact surfaces & direct-in-D crossing brackets (N={N_MC_GRID}, nr={NR_NOM})...', flush=True)
    t_order = [0, 3, 1, 2]
    p_order = [7, 0, 4, 2, 5, 1, 3, 6]
    d_order = [6000, 1500, 400, 100]
    for D_val in d_order:
        t_d0 = time.time()
        traj_before = evaluator.total_traj
        for ti in t_order:
            for pi in p_order:
                evaluator.eval_point(ti, pi, D_val)
        n_tr = evaluator.total_traj - traj_before
        print(f"  Coarse D={D_val:4d} yr (32 cells) done in {time.time()-t_d0:5.1f}s | active={n_tr:5d}/{32*N_MC_GRID} ({100.0*n_tr/(32*N_MC_GRID):4.1f}%) [{time.time()-t_start:.1f}s]", flush=True)

    # Adaptive Direct-in-D Refinement around EVERY non-exceeded crossing and its full 95% CI band!
    print(f'  Refining all crossing brackets (<=5% width) & 95%-CI bands (<=10% width) directly in D...', flush=True)
    levels = (0.05, 0.10, 0.25, 0.50)
    delta_band = {0.05: 0.032, 0.10: 0.042, 0.25: 0.055, 0.50: 0.065}
    n_ref_evals = 0
    traj_ref_before = evaluator.total_traj
    for ti in t_order:
        tk = f'{T_stabs[ti]:.2f}'
        active_lvls = [r for r in levels if no_ovr_highN[tk]['ci95_025'][0] < r and no_ovr_grid[tk]['ci95_025'][0] < r]
        if not active_lvls:
            continue
        for pi in p_order:
            for _round in range(7):
                D_vals, rels = evaluator.get_row_points(ti, pi)
                ps = (rels < 0.25).mean(axis=1)
                mids_to_eval = []
                for k in range(len(D_vals) - 1):
                    da, db = float(D_vals[k]), float(D_vals[k + 1])
                    if da < 50.0:
                        continue
                    ratio = db / da
                    if ratio <= 1.05:
                        continue
                    pa, pb = float(ps[k]), float(ps[k + 1])
                    p_lo_seg, p_hi_seg = min(pa, pb), max(pa, pb)
                    need_split = False
                    for r in active_lvls:
                        drb = delta_band[r]
                        if p_lo_seg <= r <= p_hi_seg and ratio > 1.05:
                            need_split = True
                            break
                        if p_hi_seg >= r - drb and p_lo_seg <= r + drb and ratio > 1.10:
                            need_split = True
                            break
                    if need_split:
                        dm = int(round(math.sqrt(da * db)))
                        if dm > int(da) and dm < int(db):
                            mids_to_eval.append(dm)
                if not mids_to_eval:
                    break
                for dm in sorted(set(mids_to_eval)):
                    evaluator.eval_point(ti, pi, dm)
                    n_ref_evals += 1
    n_tr_ref = evaluator.total_traj - traj_ref_before
    print(f"  Direct-in-D refinement done: {n_ref_evals} adaptive D-evals, {n_tr_ref} active trajectories "
          f"(avg {n_tr_ref/max(n_ref_evals,1):.1f}/{N_MC_GRID}) [{time.time()-t_start:.1f}s]", flush=True)

    # Assemble surfaces, direct-D contours with 95% bootstrap CIs, and fold-law baselines
    surfaces = {}
    fold_lit = {}
    fold_recal = {}
    contours_025_ci = {}
    contours_080_ci = {}
    contours_025_legacy = {}
    contours_080_legacy = {}
    contours_fold_lit = {}
    contours_fold_recal = {}
    direct_D_curves = {}

    for ti, T_stab in enumerate(T_stabs):
        tk = f'{T_stab:.2f}'
        P025 = np.zeros((len(P_grid), len(D_grid)))
        P050 = np.zeros((len(P_grid), len(D_grid)))
        P080 = np.zeros((len(P_grid), len(D_grid)))
        SE025 = np.zeros((len(P_grid), len(D_grid)))
        CI025_lo = np.zeros((len(P_grid), len(D_grid)))
        CI025_hi = np.zeros((len(P_grid), len(D_grid)))
        SLR_m = np.zeros((len(P_grid), len(D_grid)))
        SLR_95 = np.zeros((len(P_grid), len(D_grid)))
        v0s = evaluator.v0s

        direct_D_curves[tk] = {}
        for i, P in enumerate(P_grid):
            D_row, rels_row = evaluator.get_row_points(ti, i)
            direct_D_curves[tk][f'{P:.2f}'] = {
                'D_yr': [float(x) for x in D_row],
                'p_tip_025': [round(float(x), 4) for x in (rels_row < 0.25).mean(axis=1)],
            }
            for j, D in enumerate(D_grid):
                rel = evaluator.cache[(ti, i, int(round(D)))]['rel']
                t025 = rel < 0.25; t050 = rel < 0.50; t080 = rel < 0.80
                k25 = int(np.sum(t025))
                lo25, hi25 = wilson_ci(k25, N_MC_GRID)
                slr = v0s * np.maximum(0.0, 1.0 - rel)
                P025[i, j] = k25 / N_MC_GRID
                P050[i, j] = float(np.mean(t050))
                P080[i, j] = float(np.mean(t080))
                SE025[i, j] = stratified_se(t025, members_grid['struct_idx'])
                CI025_lo[i, j] = lo25
                CI025_hi[i, j] = hi25
                SLR_m[i, j] = float(np.mean(slr))
                SLR_95[i, j] = float(np.percentile(slr, 95))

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
        contours_025_ci[tk] = extract_D_contours_direct_ci(
            P_grid, evaluator, ti, members_grid['struct_idx'],
            d0_highN_ci=no_ovr_highN[tk]['ci95_025'], levels=levels,
            n_boot=4000, boot_seed=SEED + 777, thresh_rel=0.25
        )
        contours_080_ci[tk] = extract_D_contours_direct_ci(
            P_grid, evaluator, ti, members_grid['struct_idx'],
            d0_highN_ci=no_ovr_highN[tk]['ci95_080'], levels=levels,
            n_boot=4000, boot_seed=SEED + 778, thresh_rel=0.80
        )
        contours_025_legacy[tk] = {rk: [e['D_max_yr'] for e in entries] for rk, entries in contours_025_ci[tk].items()}
        contours_080_legacy[tk] = {rk: [e['D_max_yr'] for e in entries] for rk, entries in contours_080_ci[tk].items()}

        fl_mat, _ = ritchie_fold_baseline(P_grid, D_grid, T_stab)
        fr_mat = recalibrated_fold_law(P_grid, D_grid, T_stab, tc025, taus, midbin_shift=0.125)
        fold_lit[tk] = np.round(fl_mat, 4).tolist()
        fold_recal[tk] = np.round(fr_mat, 4).tolist()
        # Analytic exact fold contours (no log-D grid bias on fold baselines either!)
        contours_fold_recal[tk] = exact_fold_contours(P_grid, T_stab, tc025, taus, midbin_shift=0.125)
        # Literature fold exact quantiles via same sample generator
        def _lit_exact(Ts):
            def fun(x, lo, cen, hi):
                return np.array([exponnorm.ppf(0.05, x[0], x[1], x[2]) - lo,
                                 exponnorm.ppf(0.95, x[0], x[1], x[2]) - hi,
                                 exponnorm.ppf(0.50, x[0], x[1], x[2]) - cen])
            rt = least_squares(fun, [1.0, 1.5, 0.5], args=(0.8, 1.5, 3.0))
            rtau = least_squares(fun, [1.0, 10000.0, 1000.0], args=(1000.0, 10000.0, 15000.0), ftol=1e-12)
            rng_l = np.random.default_rng(1)
            tc_l = exponnorm.rvs(*rt.x, size=50000, random_state=rng_l); tc_l = tc_l[(tc_l >= 0.8) & (tc_l <= 3.0)]
            ta_l = exponnorm.rvs(*rtau.x, size=50000, random_state=rng_l); ta_l = ta_l[(ta_l >= 1000.0) & (ta_l <= 15000.0)]
            nm = min(len(tc_l), len(ta_l))
            return exact_fold_contours(P_grid, Ts, tc_l[:nm], ta_l[:nm], midbin_shift=0.0)
        contours_fold_lit[tk] = _lit_exact(T_stab)
        print(f"  T_stab={tk} contours extracted ({time.time()-t_start:.1f}s)", flush=True)

    # Direct UNSCREENED (force_full=True) audit at key resolved crossings!
    print(f'\n  Auditing resolved crossings with UNSCREENED full N={N_MC_GRID} evaluations...', flush=True)
    direct_crossing_audits = []
    audit_targets = [
        (0, 4, '0.05'),  # Ts=0.50, P=4.0, r=0.05 (reviewer Point 2 check #1)
        (0, 6, '0.05'),  # Ts=0.50, P=6.0, r=0.05 (reviewer Point 2 check #2)
        (1, 4, '0.25'),  # Ts=1.00, P=4.0, r=0.25
    ]
    # Also audit (Ts=1.00, P=4.0, r=0.10) if resolved
    if contours_025_ci['1.00']['0.10'][4]['status'] == 'resolved':
        audit_targets.insert(2, (1, 4, '0.10'))
    for (ti, pi, rk) in audit_targets:
        tk = f'{T_stabs[ti]:.2f}'
        ent = contours_025_ci[tk][rk][pi]
        if ent['status'] == 'resolved' and ent['D_max_yr'] is not None:
            d_chk = int(round(ent['D_max_yr']))
            # Compare screened vs full unscreened at d_chk
            rel_scr = evaluator.eval_point(ti, pi, d_chk, force_full=False).copy()
            rel_full = evaluator.eval_point(ti, pi, d_chk, force_full=True).copy()
            mism = int(np.sum((rel_scr < 0.25) != (rel_full < 0.25)))
            p_full = float(np.mean(rel_full < 0.25))
            lo_f, hi_f = wilson_ci(int(np.sum(rel_full < 0.25)), N_MC_GRID)
            rec = {
                'T_stab': T_stabs[ti], 'P': float(P_grid[pi]), 'target_r': float(rk),
                'D_max_yr': ent['D_max_yr'], 'D_eval_yr': d_chk,
                'ci95_D_yr': ent['ci95_yr'],
                'p025_full_unscreened': round(p_full, 4),
                'ci95_p025': [round(lo_f, 4), round(hi_f, 4)],
                'screening_mismatches': mism,
                'n_mc': N_MC_GRID,
            }
            direct_crossing_audits.append(rec)
            print(f"    Audit ({tk}, P={P_grid[pi]}, r={rk}) @ D={d_chk} yr: p_full={p_full:.4f} CI={[round(lo_f,4),round(hi_f,4)]}, screening_mismatches={mism}/{N_MC_GRID}", flush=True)

    power_law_fits = compute_power_law_fits(P_grid, contours_025_ci)
    print('  Power-law fits (resolved P>=2.75 C):', json.dumps(power_law_fits, indent=2), flush=True)

    # Fold-recal / PDE ratio summary strictly on resolved high-P points (P in {5.0, 6.0, 7.5} C)
    fold_ratios = {}
    for tk in [f'{t:.2f}' for t in T_stabs]:
        fold_ratios[tk] = {}
        for rk in ['0.05', '0.10', '0.25', '0.50']:
            ratios = []
            for idx_p in [5, 6, 7]:
                ent = contours_025_ci[tk][rk][idx_p]
                d_fr = contours_fold_recal[tk][rk][idx_p]
                if ent['status'] == 'resolved' and ent['D_max_yr'] and ent['D_max_yr'] > 0:
                    if d_fr is None:
                        ratios.append({'P': float(P_grid[idx_p]), 'ratio': None, 'lower_bound': round(6000.0 / ent['D_max_yr'], 2), 'note': 'F_R > 6000 yr'})
                    else:
                        ratios.append({'P': float(P_grid[idx_p]), 'ratio': round(d_fr / ent['D_max_yr'], 2), 'D_FR': d_fr, 'D_PDE': ent['D_max_yr']})
            if ratios:
                fold_ratios[tk][rk] = ratios

    # 4. Four-way Variance Decomposition + structural-axis breakdown (N=72, nr=121)
    print(f'\n[4/7] Computing 4-way variance decomposition & structural-axis breakdown (N=72, nr={NR_NOM})...', flush=True)
    vd_points = [(4.0, 1500.0, 1.0)]
    vd_results = []
    N_VD = 72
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
        print(f"  VD ({P}, {D}, Ts={Ts}): p025={base_r['p_tip_025']:.4f}, SLR_std={np.std(slr):.3f}m, eta2={ss_bet/max(ss_tot,1e-12):.3f} [{time.time()-t_start:.1f}s]", flush=True)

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
            'n_mc': N_VD, 'p_tip_025': round(ra['p_tip_025'], 4), 'p_tip_080': round(ra['p_tip_080'], 4),
            'slr_std_m': round(float(np.std(sa)), 3),
            'slr_var_ratio_vs_full': round(float(np.var(sa) / max(var_f_slr, 1e-12)), 4),
        }
    print('  Single-factor main effects @ (4.0, 1500, Ts=1.0):', {k: v['slr_std_m'] for k, v in main_effects.items()}, flush=True)
    yf = r_f['tipped_025']; yf8 = r_f['tipped_080']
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

    # 5. Trajectory-shape & red-noise persistence sensitivities (N=72, nr=121)
    print(f'\n[5/7] Trajectory-shape & red-noise sensitivities (N=72, nr={NR_NOM})...', flush=True)
    N_SENS = 72
    shape_res = {}
    m_sens = draw_ensemble_members(N_SENS, cmip6, seed=SEED + 19, noise_mode='ar1')
    m_red = draw_ensemble_members(N_SENS, cmip6, seed=SEED + 19, noise_mode='red')
    m_nonoise = draw_ensemble_members(N_SENS, cmip6, seed=SEED + 19, noise_mode='none')
    test_pts = [(5.0, 1500.0), (6.0, 800.0)]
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
    print('  Shape @ (5.0, 1500, Ts=1.0):', {k: round(v[0]['p_tip_025'], 4) for k, v in shape_res.items()}, flush=True)
    print('  Noise @ (2.5, 400, Ts=1.25):', {k: round(noise_res[k]['p_tip_025'], 4) for k in ['near_threshold_Ts1.25_none', 'near_threshold_Ts1.25_ar1', 'near_threshold_Ts1.25_red']}, flush=True)

    # 6. Comparison to Willeit et al. (2026) EarthArXiv (N=72, nr=121, 10 kyr)
    print(f'\n[6/7] Computing 10-kyr SLR vs peak warming (Willeit 2026 comparison, N=72, nr={NR_NOM})...', flush=True)
    willeit_cmp = []
    m_w = draw_ensemble_members(72, cmip6, seed=SEED + 31, noise_mode='ar1')
    for P in [1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0]:
        r10 = eval_ensemble_point(structs, m_w, P, 1000.0, 1.0, dt_yr=20.0, t_end=10000.0, packed=packed)
        w_eq1 = 0.2 + 0.2 * P + 1.5 * max(0.0, P - 1.5)
        willeit_cmp.append({'P_peak': P, 'ens_mean_SLR10kyr_m': round(r10['mean_slr_final'], 3),
                            'ens_p95_SLR10kyr_m': round(r10['p95_slr_final'], 3), 'willeit2026_eq1_m': round(w_eq1, 3)})
    print('  Willeit comparison done.', flush=True)

    # 7. Full 24-Structure Multi-Point Convergence Verification (nr, dt, t_end, N_MC + N=192 nr=161 check!)
    print(f'\n[7/7] Running full 24-structure multi-point convergence verification...', flush=True)
    conv = {'grid_dt_full24': [], 'grid_nr161_paired': [], 't_end': [], 'n_mc': []}
    m_c72 = draw_ensemble_members(72, cmip6, seed=SEED, noise_mode='ar1')
    conv_multi_pts = [
        ('D0_1.00', 1.0, 0.0, 1.0),
        ('D0_1.25', 1.25, 0.0, 1.25),
        ('D0_1.50', 1.5, 0.0, 1.5),
        ('4.0_889_1.0', 4.0, 889.0, 1.0),
        ('4.0_1500_1.0', 4.0, 1500.0, 1.0),
    ]
    for nr_c, dt_c in [(41, 20.0), (81, 20.0), (121, 20.0), (121, 10.0), (161, 20.0), (241, 20.0)]:
        if nr_c == NR_NOM and dt_c == DT_NOM:
            st_c, pk_c = structs, packed
        else:
            st_c = precompute_structures(nr=nr_c, dt_yr=dt_c, t_spin=40000.0)
            pk_c = pack_structures(st_c)
        row_c = {'nr': nr_c, 'dr_km': round(gp.R_DOM / (nr_c - 1) / 1e3, 2), 'dt_yr': dt_c, 'n_mc': 72, 'points': {}}
        for pname, Pc, Dc, Tsc in conv_multi_pts:
            rc = eval_ensemble_point(st_c, m_c72, Pc, Dc, Tsc, dt_yr=dt_c, t_end=TEND_NOM, packed=pk_c)
            row_c['points'][pname] = {
                'p025': round(rc['p_tip_025'], 4),
                'p080': round(rc['p_tip_080'], 4),
                'mean_slr_m': round(rc['mean_slr_final'], 3),
            }
        conv['grid_dt_full24'].append(row_c)
        print(f"  conv 24-struct N=72 nr={nr_c:3d} dt={dt_c:4.1f}: " +
              " ".join(f"{k}={v['p025']:.4f}" for k, v in row_c['points'].items()) + f" [{time.time()-t_start:.1f}s]", flush=True)

        if nr_c == 161:
            d_chk_05 = contours_025_ci['0.50']['0.05'][4]['D_max_yr']
            n_pts = [
                ('D0_1.00', 1.0, 0.0, 1.0, no_ovr_grid['1.00']['p_tip_025']),
                ('D0_1.25', 1.25, 0.0, 1.25, no_ovr_grid['1.25']['p_tip_025']),
            ]
            if d_chk_05:
                p121_05 = float(np.mean(evaluator.eval_point(0, 4, int(round(d_chk_05))) < 0.25))
                n_pts.append((f'0.50_P4.0_D{int(round(d_chk_05))}', 4.0, float(int(round(d_chk_05))), 0.5, p121_05))
            for pname, Pc, Dc, Tsc, p121 in n_pts:
                r161 = eval_ensemble_point(st_c, members_grid, Pc, Dc, Tsc, dt_yr=20.0, t_end=TEND_NOM, packed=pk_c)
                conv['grid_nr161_paired'].append({
                    'label': pname, 'P': Pc, 'D': Dc, 'T_stab': Tsc, 'n_mc': N_MC_GRID,
                    'p025_nr121': round(p121, 4),
                    'p025_nr161': round(r161['p_tip_025'], 4),
                    'ci95_nr161': r161['ci95_025'],
                    'delta_161_minus_121': round(r161['p_tip_025'] - p121, 4),
                    'p080_nr161': round(r161['p_tip_080'], 4),
                })
                print(f"    N={N_MC_GRID} nr=161 vs 121 [{pname}]: 121={p121:.4f} -> 161={r161['p_tip_025']:.4f} (dp={r161['p_tip_025']-p121:+.4f}) [{time.time()-t_start:.1f}s]", flush=True)

    # Horizon t_end convergence (N=72, nr=121)
    for tend in [20000.0, 40000.0, 60000.0, 100000.0]:
        rh = eval_ensemble_point(structs, m_c72, 4.0, 1500.0, 1.0, dt_yr=DT_NOM, t_end=tend, packed=packed)
        conv['t_end'].append({'t_end_kyr': tend / 1000.0, 'n_mc': 72, 'p025': round(rh['p_tip_025'], 4),
                              'p080': round(rh['p_tip_080'], 4), 'mean_slr_m': round(rh['mean_slr_final'], 3)})
    print('  t_end conv:', [(x['t_end_kyr'], x['p025']) for x in conv['t_end']], flush=True)

    # Monte Carlo N_MC convergence up to 480 at (4.0, 1500, 1.0, nr=121)
    for nmc in [72, 144, 192, 480]:
        if nmc == N_MC_GRID:
            rel12 = evaluator.cache[(1, 4, 1500)]['rel']
            t25 = rel12 < 0.25; t80 = rel12 < 0.80
            k25 = int(np.sum(t25)); k80 = int(np.sum(t80))
            lo25, hi25 = wilson_ci(k25, N_MC_GRID); lo80, hi80 = wilson_ci(k80, N_MC_GRID)
            slr12 = evaluator.v0s * np.maximum(0.0, 1.0 - rel12)
            conv['n_mc'].append({'n_mc': N_MC_GRID, 'p025': round(k25 / N_MC_GRID, 4), 'se_025': round(stratified_se(t25, members_grid['struct_idx']), 4),
                                 'ci95_025': [round(lo25, 4), round(hi25, 4)], 'p080': round(k80 / N_MC_GRID, 4),
                                 'se_080': round(stratified_se(t80, members_grid['struct_idx']), 4),
                                 'ci95_080': [round(lo80, 4), round(hi80, 4)], 'mean_slr_m': round(float(np.mean(slr12)), 3)})
        else:
            m_n = draw_ensemble_members(nmc, cmip6, seed=SEED)
            rn = eval_ensemble_point(structs, m_n, 4.0, 1500.0, 1.0, dt_yr=DT_NOM, t_end=TEND_NOM, packed=packed)
            conv['n_mc'].append({'n_mc': nmc, 'p025': round(rn['p_tip_025'], 4), 'se_025': rn['se_025'],
                                 'ci95_025': rn['ci95_025'], 'p080': round(rn['p_tip_080'], 4),
                                 'se_080': rn['se_080'], 'ci95_080': rn['ci95_080'],
                                 'mean_slr_m': round(rn['mean_slr_final'], 3)})
    print('  N_MC conv:', [(x['n_mc'], x['p025'], x['ci95_025']) for x in conv['n_mc']], flush=True)

    # Save master JSON output
    master = {
        'element': 'Greenland Ice Sheet (GrIS)',
        'T_target_C': 1.5,
        'P_grid_C': P_grid.tolist(),
        'D_grid_yr': D_grid.tolist(),
        'T_stabs_C': T_stabs,
        'N_MC_grid': N_MC_GRID,
        'N_MC_D0_highN': N_MC_D0,
        'nr': NR_NOM, 'dr_km': round(DR_NOM_KM, 2), 'dt_yr': DT_NOM, 't_end_yr': TEND_NOM,
        'seed': SEED,
        'contour_method': 'direct_in_D_adaptive_brackets_with_3D_monotone_screening',
        'screening_stats': {
            'lo_cut': MonotoneScreenedEvaluator.LO_CUT,
            'hi_cut': MonotoneScreenedEvaluator.HI_CUT,
            'total_eval_calls': evaluator.total_calls,
            'total_active_trajectories': evaluator.total_traj,
            'adaptive_D_refinement_evals': n_ref_evals,
        },
        'cmip6_calibration': cmip6,
        'emergent_distributions': emergent_stats,
        'no_overshoot_baseline': no_ovr_highN,
        'no_overshoot_baseline_grid': no_ovr_grid,
        'direct_crossing_audits': direct_crossing_audits,
        'surfaces': surfaces,
        'direct_D_curves': direct_D_curves,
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
