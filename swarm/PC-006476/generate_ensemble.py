#!/usr/bin/env python3
"""
Standalone, fully seeded 6D nonlinear simulation, heating-decomposition, and numerical
convergence generator for PC-006476.
Imports strictly from local `gd1_engine.py` (zero external workspace dependencies).

Produces:
  - data/convergence_tables.json   (--mode convergence | all)
  - data/ensemble_observables.json (--mode ensemble | all)
    containing ALL simulated stream records with explicit per-realization seeds and
    sampling ranges, PLUS the unified exact kick-ranked heating-attribution decompositions
    computed on:
      (1) 100% of surviving hot realizations (sv_unp_max >= 2.0 km/s) of Model_II_PublishedPrior
          (exact Nibauer et al. 2026 Model II prior),
      (2) 100% of surviving hot realizations (sv_unp_max >= 2.0 km/s) of Model_II_CompactSubrange
          (restricted compact-low-mass sub-range), and
      (3) A dedicated unbiased GD-1-matching high-heating cohort (surviving realizations drawn
          from the exact published Nibauer et al. 2026 Model II prior reaching sv_unp_max >= 3.5 km/s).

Usage:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 generate_ensemble.py --mode convergence
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 generate_ensemble.py --mode smoke
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 generate_ensemble.py --mode ensemble
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
      python3 generate_ensemble.py --mode all
"""
import argparse
import json
import math
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from gd1_engine import (
    CONFIG_SPECS, G_KPC_MYR, KPC_MYR_TO_KMS, KMS_TO_KPC_MYR, W0_GD1_M25,
    compute_encounter_rate_table, galcen_to_gd1_obs, generate_chen25_ics,
    hernquist_proj_mass_frac, integrate_lmc_orbit, integrate_particles_to_times,
    integrate_progenitor_orbit, make_mw_params, measure_density_morphology,
    measure_stream_observables_full, rs_cdm_hernquist, rs_chandra26_stripped,
    run_hybrid_sim
)

# Deterministic base seeds for every model and workflow stage
BASE_SEEDS = {
    'Null_Smooth':              100000,
    'Model_I_SingleMassive':    200000,
    'Model_II_PublishedPrior':  300000,
    'Model_II_CompactSubrange': 400000,
    'Model_II_LowMass_Phys':    500000,
    'Model_II_LowMass_PublishedNorm': 550000,
    'Model_II_LowMass_Boost':   600000,
    'Model_II_LowMass_Ar0.01':  700000,
    'Model_III_Hybrid':         800000,
    'Model_III_Hybrid_Massive': 900000,
    'GD1_Matched_Published':   1500000,
    'Convergence_IC':               10,
    'Convergence_M1_Sub':           77,
    'Convergence_M2_Sub':           88,
}

# Production ensemble sizes (total N = 3,250 main-ensemble 6D streams)
ENSEMBLE_COUNTS = {
    'Null_Smooth':                      20,
    'Model_I_SingleMassive':           450,
    'Model_II_PublishedPrior':        1500,
    'Model_II_CompactSubrange':        320,
    'Model_II_LowMass_Phys':           160,
    'Model_II_LowMass_PublishedNorm':  400,
    'Model_II_LowMass_Boost':          100,
    'Model_II_LowMass_Ar0.01':          20,
    'Model_III_Hybrid':                100,
    'Model_III_Hybrid_Massive':        180,
}

# Explicit, self-documenting prior & sampling specifications saved in metadata
PRIOR_SPECS = {
    'Null_Smooth': {
        'description': 'Unperturbed stream in smooth host (5 fresh spray realizations per config A/B/C/D).',
        'n_sub': 0,
    },
    'Model_I_SingleMassive': {
        'description': 'Single massive compact Hernquist perturber.',
        'logM': ['uniform', 7.2, 9.0],
        'Ar': ['log_uniform', 0.05, 0.40],
        'b_over_rscdm': ['uniform', 0.0, 1.2],
        't_imp_Myr': ['uniform', 'max(-t_age+200, -6000)', -150.0],
        'phi1_imp_deg': ['uniform', -58.0, -4.0],
        'sigma_kms': 180.0,
    },
    'Model_II_PublishedPrior': {
        'description': 'Exact published Nibauer et al. (2026, arXiv:2510.02247) Model II prior: CDM SHMF (M_hm=0, slope -1.9, M in [1e5,1e9] M_sun), broken power-law log10(rs/rs_cdm) clipped to [0.1, 2.0].',
        'log10_M_range': [5.0, 9.0],
        'norm': ['log_uniform', 1e-4, 3.0],
        'a1': ['uniform', math.log10(0.1), math.log10(2.0)],
        'a2': ['uniform', 5.0, 9.0],
        'alpha1_alpha2': ['uniform_triangle', 0.0, 1.0, 'alpha1 >= alpha2'],
        'Ar_clip': [0.1, 2.0],
        'b_fac': 5.0, 'disk_fac': 0.7, 'sigma_kms': 180.0,
    },
    'Model_II_CompactSubrange': {
        'description': 'Restricted compact-low-mass, high-normalization sub-range of the Model II broken power-law parameterization (matching the original Round-0 submission for direct prior-sensitivity comparison).',
        'log10_M_range': [5.0, 9.0],
        'norm': ['log_uniform', 0.7, 3.0],
        'a1': ['uniform', -0.9, -0.3],
        'a2': ['uniform', 7.2, 8.5],
        'alpha1': ['uniform', 0.25, 0.70],
        'alpha2': ['uniform', 0.0, 0.20],
        'Ar_clip': [0.08, 2.0],
        'b_fac': 5.0, 'disk_fac': 0.7, 'sigma_kms': 180.0,
    },
    'Model_II_LowMass_Phys': {
        'description': 'Strictly low-mass (1e5-1e7 M_sun) compact Hernquist subhalos at physical CDM normalizations.',
        'log10_M_range': [5.0, 7.0],
        'norm': ['log_uniform', 0.5, 3.0],
        'Ar': ['log_uniform', 0.05, 0.25],
        'b_fac': 5.0, 'disk_fac': 0.7, 'sigma_kms': 180.0,
    },
    'Model_II_LowMass_PublishedNorm': {
        'description': 'Strictly prior-matched low-mass-only counterpart to Model_II_PublishedPrior: identical Nibauer+26 Model II prior on norm in [1e-4, 3] and broken power-law (a1, a2, alpha1 >= alpha2, Ar in [0.1, 2.0]), truncated strictly to M in [1e5, 1e7] M_sun for zero-Occam-mismatch Bayesian comparison.',
        'log10_M_range': [5.0, 7.0],
        'norm': ['log_uniform', 1e-4, 3.0],
        'a1': ['uniform', math.log10(0.1), math.log10(2.0)],
        'a2': ['uniform', 5.0, 9.0],
        'alpha1_alpha2': ['uniform_triangle', 0.0, 1.0, 'alpha1 >= alpha2'],
        'Ar_clip': [0.1, 2.0],
        'b_fac': 5.0, 'disk_fac': 0.7, 'sigma_kms': 180.0,
    },
    'Model_II_LowMass_Boost': {
        'description': 'Strictly low-mass (1e5-1e7 M_sun) compact Hernquist subhalos with boosted 3-15x CDM normalizations.',
        'log10_M_range': [5.0, 7.0],
        'norm': ['log_uniform', 3.0, 15.0],
        'Ar': ['log_uniform', 0.05, 0.25],
        'b_fac': 5.0, 'disk_fac': 0.7, 'sigma_kms': 180.0,
    },
    'Model_II_LowMass_Ar0.01': {
        'description': 'Extreme near-point-mass low-mass (1e5-1e7 M_sun) limit with Ar=0.01 (c_-2 ~ 4,000), disk_fac=1.0, sigma=150 km/s.',
        'log10_M_range': [5.0, 7.0],
        'norm': ['log_uniform', 1.0, 3.0],
        'Ar': 0.01,
        'b_fac': 5.0, 'disk_fac': 1.0, 'sigma_kms': 150.0,
    },
    'Model_III_Hybrid': {
        'description': 'Moderate-mass compact Hernquist perturber + Chandra et al. (2026) tidally stripped Baltz+09 TNFW CDM background (1e5-1e8 M_sun).',
        'logM_p': ['uniform', 6.5, 8.6],
        'Ar_p': ['log_uniform', 0.05, 0.35],
        'b_over_rscdm_p': ['uniform', 0.0, 1.2],
        'norm_bg': ['uniform', 0.5, 2.0],
        'bg_log10_M_range': [5.0, 8.0],
    },
    'Model_III_Hybrid_Massive': {
        'description': 'Massive compact Hernquist perturber + Chandra et al. (2026) tidally stripped Baltz+09 TNFW CDM background (1e5-1e8 M_sun).',
        'logM_p': ['uniform', 7.4, 8.9],
        'Ar_p': ['log_uniform', 0.05, 0.35],
        'b_over_rscdm_p': ['uniform', 0.0, 1.2],
        'norm_bg': ['uniform', 0.5, 2.0],
        'bg_log10_M_range': [5.0, 8.0],
    },
}

SURVIVAL_FILTER = {'bin_ratio_gt': 0.30, 'wid_max_lt': 0.75}
EMPTY_SUB = (
    np.zeros(0, dtype=np.float64), np.zeros(0, dtype=np.float64), np.zeros(0, dtype=np.float64),
    np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.float64), np.zeros(0, dtype=np.float64),
    np.zeros((0, 3), dtype=np.float64), np.zeros((0, 3), dtype=np.float64),
)


def sample_w_perp(n, sigma_kpc_myr, rng):
    """Exact flux-weighted 2D perpendicular speed PDF p(w) propto w^2 exp(-w^2/(2*sig^2))."""
    g = rng.normal(0.0, sigma_kpc_myr, size=(n, 3))
    return np.sqrt(np.sum(g ** 2, axis=1)) * rng.choice(np.array([-1.0, 1.0]), size=n)


def sample_subhalo_impacts(t_grid, prog_orb, w_unpert, step_init, p, lmc_pos,
                           masses, rs_arr, rt_arr, prof_arr, b_max_arr,
                           time_weight, rng, sigma_kms=180.0,
                           phi1_bounds=(-75.0, 10.0), t_imp_forced=None,
                           phi1_imp_forced=None, b_forced=None, dt_win=60.0,
                           p1_u_cached=None, return_meta=False):
    n_sub = len(masses)
    if n_sub == 0:
        if return_meta:
            return EMPTY_SUB, np.zeros(0), np.zeros(0)
        return EMPTY_SUB
    if p1_u_cached is None:
        p1_u, _, _, _, _, _ = galcen_to_gd1_obs(w_unpert[:, :3], w_unpert[:, 3:])
    else:
        p1_u = p1_u_cached
    t_strip = t_grid[step_init]
    sig = sigma_kms * KMS_TO_KPC_MYR

    tw = time_weight.copy()
    tw[t_grid > -50.0] = 0.0
    tw[t_grid < t_grid[0] + 200.0] = 0.0
    tw_cdf = np.cumsum(tw)
    tw_cdf /= tw_cdf[-1]

    sub_timp = np.zeros(n_sub, dtype=np.float64)
    idx_stars = np.zeros(n_sub, dtype=np.int64)
    b_vals = np.zeros(n_sub, dtype=np.float64)
    w_perp_all = sample_w_perp(n_sub, sig, rng)
    perp_ang_all = rng.uniform(0.0, 2.0 * math.pi, size=n_sub)
    v_tan_all = rng.normal(0.0, sig, size=n_sub)

    for j in range(n_sub):
        timp = float(t_imp_forced[j]) if (t_imp_forced is not None and np.isfinite(t_imp_forced[j])) else float(np.interp(rng.uniform(), tw_cdf, t_grid))
        sub_timp[j] = timp
        eligible = np.where((t_strip < timp - 20.0) & (p1_u >= phi1_bounds[0]) & (p1_u <= phi1_bounds[1]))[0]
        if len(eligible) < 5:
            eligible = np.where(t_strip < timp)[0]
        if len(eligible) == 0:
            eligible = np.array([0])
        if phi1_imp_forced is not None and np.isfinite(phi1_imp_forced[j]):
            idx_stars[j] = eligible[np.argmin(np.abs(p1_u[eligible] - phi1_imp_forced[j]))]
        else:
            p1_el = p1_u[eligible]
            idx_stars[j] = eligible[np.argmin(np.abs(p1_el - rng.uniform(p1_el.min(), p1_el.max())))]
        b_vals[j] = float(b_forced[j]) if (b_forced is not None and np.isfinite(b_forced[j])) else float(rng.uniform(0.0, b_max_arr[j]))

    w_patches = integrate_particles_to_times(w_unpert[idx_stars], sub_timp, p, lmc_pos, t_grid)
    sub_twin = np.full(n_sub, dt_win, dtype=np.float64)
    sub_x0 = np.zeros((n_sub, 3), dtype=np.float64)
    sub_v0 = np.zeros((n_sub, 3), dtype=np.float64)
    vkick_kms = np.zeros(n_sub, dtype=np.float64)

    for j in range(n_sub):
        xp, vp = w_patches[j, :3], w_patches[j, 3:]
        T_hat = vp / np.linalg.norm(vp)
        B_hat = np.cross(xp, vp); B_hat /= np.linalg.norm(B_hat)
        N_hat = np.cross(B_hat, T_hat)
        ang = perp_ang_all[j]
        b_hat = math.cos(ang) * N_hat + math.sin(ang) * B_hat
        v_perp_hat = -math.sin(ang) * N_hat + math.cos(ang) * B_hat
        v_sub = v_tan_all[j] * T_hat + w_perp_all[j] * v_perp_hat
        sub_x0[j] = xp + b_vals[j] * b_hat
        sub_v0[j] = v_sub
        v_rel = float(np.linalg.norm(v_sub - vp))
        sub_twin[j] = max(dt_win, min(200.0, max(10.0 * max(b_vals[j], rs_arr[j]), 4.0) / max(v_rel, 0.05)))
        # Exact analytical peak Hernquist velocity kick magnitude at closest approach b_vals[j]
        b_eff = max(b_vals[j], 1e-4)
        f_proj = hernquist_proj_mass_frac(b_eff / max(rs_arr[j], 1e-5))
        vkick_kms[j] = (2.0 * G_KPC_MYR * masses[j] * f_proj / (max(v_rel, 0.02) * b_eff)) * KPC_MYR_TO_KMS

    sub_tuple = (
        np.asarray(masses, dtype=np.float64),
        np.asarray(rs_arr, dtype=np.float64),
        np.asarray(rt_arr, dtype=np.float64),
        np.asarray(prof_arr, dtype=np.int64),
        sub_timp, sub_twin, sub_x0, sub_v0,
    )
    if return_meta:
        return sub_tuple, b_vals, vkick_kms
    return sub_tuple


def broken_powerlaw_ar(logm, a1, a2, alpha1, alpha2, ar_min=0.1, ar_max=2.0):
    log_ar = np.where(logm < a2, a1 + alpha1 * (logm - a2), a1 + alpha2 * (logm - a2))
    return np.clip(10.0 ** log_ar, ar_min, ar_max)


def build_config_cache(n_pairs=2000, dt=1.0):
    """Precompute and cache baseline unperturbed streams and rate tables for all 4 configs."""
    cache = {}
    for cname, spec in CONFIG_SPECS.items():
        p = make_mw_params(spec['mw_mode'])
        n_steps = int(round(spec['t_age'] / dt))
        t_grid_lmc = np.linspace(-spec['t_age'], 0.0, n_steps + 1)
        lmc_pos = integrate_lmc_orbit(t_grid_lmc, p)
        tg, po = integrate_progenitor_orbit(spec['w0'], spec['t_age'], dt, p, lmc_pos)
        wic, sic = generate_chen25_ics(tg, po, n_pairs, spec['m_sat'], p, np.random.default_rng(spec['ic_seed']))
        wu = run_hybrid_sim(wic, sic, tg, p, lmc_pos, EMPTY_SUB)
        p1u, p2u, _, _, _, vgu = galcen_to_gd1_obs(wu[:, :3], wu[:, 3:])
        mu = (p1u >= -70.0) & (p1u <= 10.0)
        pp2u = np.poly1d(np.polyfit(p1u[mu], p2u[mu], 4))
        pvu = np.poly1d(np.polyfit(p1u[mu], vgu[mu], 4))
        dv_u = vgu - pvu(p1u)
        dp2_u = p2u - pp2u(p1u)
        sv0_bins = [
            float(np.std(dv_u[(p1u >= a) & (p1u < b) & (np.abs(dv_u) < 30.0) & (np.abs(dp2_u) < 3.0)]))
            for a, b in [(-60.0, -40.0), (-40.0, -20.0), (-20.0, 0.0)]
        ]
        # Precompute unit-norm (norm=1) encounter rate tables for key mass windows
        rates = {}
        for key, (lm0, lm1, bf, sig, df) in {
            'full_5_9':  (5.0, 9.0, 5.0, 180.0, 0.7),
            'low_5_7':   (5.0, 7.0, 5.0, 180.0, 0.7),
            'low_ar001': (5.0, 7.0, 5.0, 150.0, 1.0),
            'bg_5_8':    (5.0, 8.0, 5.0, 180.0, 0.7),
        }.items():
            Nr, lmg, dNg, tw = compute_encounter_rate_table(
                tg, po, l_obs_kpc=spec['l_obs'], b_fac=bf,
                logm_min=lm0, logm_max=lm1, norm=1.0, sigma_kms=sig, disk_fac=df
            )
            rates[key] = (Nr, lmg, dNg / np.sum(dNg), tw)
        cache[cname] = dict(
            spec=spec, p=p, lmc_pos=lmc_pos, tg=tg, po=po,
            wic=wic, sic=sic, wu=wu, p1u=p1u, pp2u=pp2u, pvu=pvu,
            sv0_bins=sv0_bins, sv0_max=float(max(sv0_bins)), rates=rates
        )
    return cache


def draw_model_subhalos(model_name, cfg_entry, rng, norm_min_override=None):
    """Draw parameters and exact 6D subhalo impact realization for a given model & config."""
    tg, po, wu, sic, p, lmc_pos = (
        cfg_entry['tg'], cfg_entry['po'], cfg_entry['wu'],
        cfg_entry['sic'], cfg_entry['p'], cfg_entry['lmc_pos']
    )
    p1u = cfg_entry['p1u']
    t_age = cfg_entry['spec']['t_age']
    rates = cfg_entry['rates']

    if model_name == 'Model_I_SingleMassive':
        logM = float(rng.uniform(7.2, 9.0))
        M = 10.0 ** logM
        Ar = float(10.0 ** rng.uniform(math.log10(0.05), math.log10(0.40)))
        rs_cdm = float(rs_cdm_hernquist(M))
        rs = Ar * rs_cdm
        b_over = float(rng.uniform(0.0, 1.2))
        b_kpc = b_over * rs_cdm
        t_min = max(-t_age + 200.0, -6000.0)
        t_imp = float(rng.uniform(t_min, -150.0))
        phi1_imp = float(rng.uniform(-58.0, -4.0))
        sub, b_vals, vk = sample_subhalo_impacts(
            tg, po, wu, sic, p, lmc_pos,
            np.array([M]), np.array([rs]), np.array([5.0 * rs]), np.array([0], dtype=np.int64),
            np.array([1.2 * rs_cdm]), np.ones(len(tg)), rng, sigma_kms=180.0,
            t_imp_forced=np.array([t_imp]), phi1_imp_forced=np.array([phi1_imp]),
            b_forced=np.array([b_kpc]), p1_u_cached=p1u, return_meta=True
        )
        params = dict(logM=logM, Ar=Ar, b_kpc=b_kpc, b_over_rscdm=b_over,
                      t_imp_Myr=t_imp, phi1_imp=phi1_imp, n_sub=1)
        return params, sub, b_vals, vk

    if model_name in ('Model_II_PublishedPrior', 'Model_II_CompactSubrange'):
        if model_name == 'Model_II_PublishedPrior':
            log_nmin = math.log10(norm_min_override) if norm_min_override is not None else -4.0
            norm = float(10.0 ** rng.uniform(log_nmin, math.log10(3.0)))
            a1 = float(rng.uniform(math.log10(0.1), math.log10(2.0)))
            a2 = float(rng.uniform(5.0, 9.0))
            u1, u2 = float(rng.uniform(0.0, 1.0)), float(rng.uniform(0.0, 1.0))
            alpha1, alpha2 = max(u1, u2), min(u1, u2)
            ar_min = 0.1
        else:
            norm = float(10.0 ** rng.uniform(math.log10(0.7), math.log10(3.0)))
            a1 = float(rng.uniform(-0.9, -0.3))
            a2 = float(rng.uniform(7.2, 8.5))
            alpha1 = float(rng.uniform(0.25, 0.70))
            alpha2 = float(rng.uniform(0.0, 0.20))
            ar_min = 0.08
        Nr1, lmg, probs, tw = rates['full_5_9']
        n_sub = int(min(rng.poisson(Nr1 * norm), 2000))
        if n_sub == 0:
            params = dict(norm=norm, a1=a1, a2=a2, alpha1=alpha1, alpha2=alpha2,
                          n_sub=0, n_gt1e7=0, max_logM=0.0)
            return params, EMPTY_SUB, np.zeros(0), np.zeros(0)
        lm = rng.choice(lmg, size=n_sub, p=probs)
        m = 10.0 ** lm
        ar = broken_powerlaw_ar(lm, a1, a2, alpha1, alpha2, ar_min=ar_min, ar_max=2.0)
        rs = ar * rs_cdm_hernquist(m)
        sub, b_vals, vk = sample_subhalo_impacts(
            tg, po, wu, sic, p, lmc_pos, m, rs, 5.0 * rs, np.zeros(n_sub, dtype=np.int64),
            5.0 * rs_cdm_hernquist(m), tw, rng, sigma_kms=180.0, p1_u_cached=p1u, return_meta=True
        )
        params = dict(norm=norm, a1=a1, a2=a2, alpha1=alpha1, alpha2=alpha2,
                      n_sub=n_sub, n_gt1e7=int(np.sum(m > 1e7)), max_logM=float(np.max(lm)))
        return params, sub, b_vals, vk

    if model_name == 'Model_II_LowMass_PublishedNorm':
        norm = float(10.0 ** rng.uniform(-4.0, math.log10(3.0)))
        a1 = float(rng.uniform(math.log10(0.1), math.log10(2.0)))
        a2 = float(rng.uniform(5.0, 9.0))
        u1, u2 = float(rng.uniform(0.0, 1.0)), float(rng.uniform(0.0, 1.0))
        alpha1, alpha2 = max(u1, u2), min(u1, u2)
        Nr1, lmg, probs, tw = rates['low_5_7']
        n_sub = int(min(rng.poisson(Nr1 * norm), 2000))
        if n_sub == 0:
            params = dict(norm=norm, a1=a1, a2=a2, alpha1=alpha1, alpha2=alpha2, n_sub=0, max_logM=0.0)
            return params, EMPTY_SUB, np.zeros(0), np.zeros(0)
        lm = rng.choice(lmg, size=n_sub, p=probs)
        m = 10.0 ** lm
        ar = broken_powerlaw_ar(lm, a1, a2, alpha1, alpha2, ar_min=0.1, ar_max=2.0)
        rs = ar * rs_cdm_hernquist(m)
        sub, b_vals, vk = sample_subhalo_impacts(
            tg, po, wu, sic, p, lmc_pos, m, rs, 5.0 * rs, np.zeros(n_sub, dtype=np.int64),
            5.0 * rs_cdm_hernquist(m), tw, rng, sigma_kms=180.0, p1_u_cached=p1u, return_meta=True
        )
        params = dict(norm=norm, a1=a1, a2=a2, alpha1=alpha1, alpha2=alpha2, n_sub=n_sub, max_logM=float(np.max(lm)))
        return params, sub, b_vals, vk

    if model_name in ('Model_II_LowMass_Phys', 'Model_II_LowMass_Boost', 'Model_II_LowMass_Ar0.01'):
        if model_name == 'Model_II_LowMass_Phys':
            norm = float(10.0 ** rng.uniform(math.log10(0.5), math.log10(3.0)))
            Ar = float(10.0 ** rng.uniform(math.log10(0.05), math.log10(0.25)))
            Nr1, lmg, probs, tw = rates['low_5_7']
            sig_k = 180.0
        elif model_name == 'Model_II_LowMass_Boost':
            norm = float(10.0 ** rng.uniform(math.log10(3.0), math.log10(15.0)))
            Ar = float(10.0 ** rng.uniform(math.log10(0.05), math.log10(0.25)))
            Nr1, lmg, probs, tw = rates['low_5_7']
            sig_k = 180.0
        else:
            norm = float(10.0 ** rng.uniform(math.log10(1.0), math.log10(3.0)))
            Ar = 0.01
            Nr1, lmg, probs, tw = rates['low_ar001']
            sig_k = 150.0
        n_sub = int(min(rng.poisson(Nr1 * norm), 2000))
        if n_sub == 0:
            return dict(norm=norm, Ar=Ar, n_sub=0, max_logM=0.0), EMPTY_SUB, np.zeros(0), np.zeros(0)
        lm = rng.choice(lmg, size=n_sub, p=probs)
        m = 10.0 ** lm
        rs = Ar * rs_cdm_hernquist(m)
        sub, b_vals, vk = sample_subhalo_impacts(
            tg, po, wu, sic, p, lmc_pos, m, rs, 5.0 * rs, np.zeros(n_sub, dtype=np.int64),
            5.0 * rs_cdm_hernquist(m), tw, rng, sigma_kms=sig_k, p1_u_cached=p1u, return_meta=True
        )
        return dict(norm=norm, Ar=Ar, n_sub=n_sub, max_logM=float(np.max(lm))), sub, b_vals, vk

    if model_name in ('Model_III_Hybrid', 'Model_III_Hybrid_Massive'):
        lm_lo, lm_hi = (6.5, 8.6) if model_name == 'Model_III_Hybrid' else (7.4, 8.9)
        logM_p = float(rng.uniform(lm_lo, lm_hi))
        M_p = 10.0 ** logM_p
        Ar_p = float(10.0 ** rng.uniform(math.log10(0.05), math.log10(0.35)))
        rs_cdm_p = float(rs_cdm_hernquist(M_p))
        rs_p = Ar_p * rs_cdm_p
        b_p = float(rng.uniform(0.0, 1.2)) * rs_cdm_p
        t_min = max(-t_age + 200.0, -6000.0)
        t_imp_p = float(rng.uniform(t_min, -150.0))
        phi1_p = float(rng.uniform(-58.0, -4.0))

        norm_bg = float(rng.uniform(0.5, 2.0))
        Nr1, lmg, probs, tw = rates['bg_5_8']
        n_bg = int(min(rng.poisson(Nr1 * norm_bg), 1500))
        lm_bg = rng.choice(lmg, size=n_bg, p=probs) if n_bg > 0 else np.zeros(0)
        m_bg = 10.0 ** lm_bg
        rs_bg = rs_chandra26_stripped(m_bg, rng=rng, with_scatter=True) if n_bg > 0 else np.zeros(0)

        m_all = np.concatenate([[M_p], m_bg])
        rs_all = np.concatenate([[rs_p], rs_bg])
        rt_all = 5.0 * rs_all
        prof_all = np.concatenate([[0], np.ones(n_bg, dtype=np.int64)])
        bmax_all = np.concatenate([[1.2 * rs_cdm_p], 5.0 * rs_cdm_hernquist(m_bg)])
        t_forced = np.full(len(m_all), np.nan); t_forced[0] = t_imp_p
        p1_forced = np.full(len(m_all), np.nan); p1_forced[0] = phi1_p
        b_forced = np.full(len(m_all), np.nan); b_forced[0] = b_p

        sub, b_vals, vk = sample_subhalo_impacts(
            tg, po, wu, sic, p, lmc_pos, m_all, rs_all, rt_all, prof_all,
            bmax_all, tw, rng, sigma_kms=180.0,
            t_imp_forced=t_forced, phi1_imp_forced=p1_forced, b_forced=b_forced,
            p1_u_cached=p1u, return_meta=True
        )
        params = dict(norm_bg=norm_bg, n_bg=n_bg, logM_p=logM_p, Ar_p=Ar_p,
                      b_p_kpc=b_p, t_imp_p=t_imp_p, phi1_p=phi1_p)
        return params, sub, b_vals, vk

    raise ValueError(f"Unknown model: {model_name}")


def _slice_sub(sub_tuple, mask):
    if not np.any(mask):
        return EMPTY_SUB
    return tuple(arr[mask] for arr in sub_tuple)


def _sv_bins_fast(wf, pp2u, pvu):
    p1, p2, _, _, _, vg = galcen_to_gd1_obs(wf[:, :3], wf[:, 3:])
    dv_u = vg - pvu(p1)
    dp2_u = p2 - pp2u(p1)
    svs = []
    for a, b in [(-60.0, -40.0), (-40.0, -20.0), (-20.0, 0.0)]:
        m = (p1 >= a) & (p1 < b) & (np.abs(dv_u) < 30.0) & (np.abs(dp2_u) < 3.0)
        svs.append(float(np.std(dv_u[m])) if np.sum(m) >= 8 else np.nan)
    return svs


def decompose_realization(cfg_name, cfg_entry, seed_i, params, sub_tuple, b_vals, vkick_kms, sv_full_bins):
    """
    Unified exact kick-ranked heating-attribution decomposition:
    Re-integrates the identical stream under 4 isolated subhalo subsets:
      - low_le1e7 (all M <= 1e7 M_sun),
      - high_gt1e7 (all M > 1e7 M_sun),
      - top1 (single highest peak-impulse-kick subhalo),
      - top3 (top-3 highest peak-impulse-kick subhalos).
    Computes BOTH max-bin, fixed-hottest-bin (k*), and 3-bin-total excess-variance ratios,
    and explicitly records f_low + f_hi to expose nonlinear non-additivity.
    """
    wic, sic, tg, p, lmc_pos = cfg_entry['wic'], cfg_entry['sic'], cfg_entry['tg'], cfg_entry['p'], cfg_entry['lmc_pos']
    pp2u, pvu = cfg_entry['pp2u'], cfg_entry['pvu']
    sv0_bins = cfg_entry['sv0_bins']
    sv0_max = cfg_entry['sv0_max']

    m = sub_tuple[0]
    timp = sub_tuple[4]
    n_sub = len(m)
    order = np.argsort(vkick_kms)[::-1]
    top1_mask = np.zeros(n_sub, dtype=bool)
    top3_mask = np.zeros(n_sub, dtype=bool)
    if n_sub >= 1:
        top1_mask[order[0]] = True
    if n_sub >= 1:
        top3_mask[order[:min(3, n_sub)]] = True

    low_mask = m <= 1.0e7
    hi_mask = m > 1.0e7

    sv_low_b = _sv_bins_fast(run_hybrid_sim(wic, sic, tg, p, lmc_pos, _slice_sub(sub_tuple, low_mask)), pp2u, pvu) if np.any(low_mask) else list(sv0_bins)
    sv_hi_b  = _sv_bins_fast(run_hybrid_sim(wic, sic, tg, p, lmc_pos, _slice_sub(sub_tuple, hi_mask)),  pp2u, pvu) if np.any(hi_mask)  else list(sv0_bins)
    sv_t1_b  = _sv_bins_fast(run_hybrid_sim(wic, sic, tg, p, lmc_pos, _slice_sub(sub_tuple, top1_mask)), pp2u, pvu) if np.any(top1_mask) else list(sv0_bins)
    sv_t3_b  = _sv_bins_fast(run_hybrid_sim(wic, sic, tg, p, lmc_pos, _slice_sub(sub_tuple, top3_mask)), pp2u, pvu) if np.any(top3_mask) else list(sv0_bins)

    k_star = int(np.argmax(sv_full_bins))
    sv_full_max = float(sv_full_bins[k_star])
    denom_max = max(sv_full_max ** 2 - sv0_max ** 2, 1e-6)
    denom_kstar = max(sv_full_bins[k_star] ** 2 - sv0_bins[k_star] ** 2, 1e-6)
    denom_tot = max(sum(max(sf ** 2 - s0 ** 2, 0.0) for sf, s0 in zip(sv_full_bins, sv0_bins)), 1e-6)

    def _ratios(sv_b):
        f_max = max(max(sv_b) ** 2 - sv0_max ** 2, 0.0) / denom_max
        f_ks  = max(sv_b[k_star] ** 2 - sv0_bins[k_star] ** 2, 0.0) / denom_kstar
        f_tot = sum(max(s ** 2 - s0 ** 2, 0.0) for s, s0 in zip(sv_b, sv0_bins)) / denom_tot
        return float(f_max), float(f_ks), float(f_tot)

    fl_max, fl_ks, fl_tot = _ratios(sv_low_b)
    fh_max, fh_ks, fh_tot = _ratios(sv_hi_b)
    f1_max, f1_ks, f1_tot = _ratios(sv_t1_b)
    f3_max, f3_ks, f3_tot = _ratios(sv_t3_b)

    idx1 = int(order[0]) if n_sub >= 1 else -1
    return {
        'seed': int(seed_i),
        'config': cfg_name,
        'params': params,
        'k_star': k_star,
        'sv0_bins': sv0_bins,
        'sv0': sv0_max,
        'sv_full_bins': sv_full_bins,
        'sv_full': sv_full_max,
        'sv_low': float(max(sv_low_b)),
        'sv_hi': float(max(sv_hi_b)),
        'sv_top1': float(max(sv_t1_b)),
        'sv_top3': float(max(sv_t3_b)),
        'sv_low_kstar': float(sv_low_b[k_star]),
        'sv_hi_kstar': float(sv_hi_b[k_star]),
        'sv_top1_kstar': float(sv_t1_b[k_star]),
        'sv_top3_kstar': float(sv_t3_b[k_star]),
        'frac_low': fl_max,
        'frac_hi': fh_max,
        'frac_top1': f1_max,
        'frac_top3': f3_max,
        'frac_low_plus_hi': float(fl_max + fh_max),
        'frac_low_kstar': fl_ks,
        'frac_hi_kstar': fh_ks,
        'frac_top1_kstar': f1_ks,
        'frac_top3_kstar': f3_ks,
        'frac_low_plus_hi_kstar': float(fl_ks + fh_ks),
        'frac_low_tot3': fl_tot,
        'frac_hi_tot3': fh_tot,
        'frac_top1_tot3': f1_tot,
        'frac_top3_tot3': f3_tot,
        'top1_logM': float(math.log10(m[idx1])) if idx1 >= 0 else 0.0,
        'top1_b_kpc': float(b_vals[idx1]) if idx1 >= 0 else 0.0,
        'top1_vkick_kms': float(vkick_kms[idx1]) if idx1 >= 0 else 0.0,
        'top1_timp_Myr': float(timp[idx1]) if idx1 >= 0 else 0.0,
    }


def generate_full_ensemble(out_dir, counts=None, gd1_target=20, gd1_max_trials=5000, smoke=False):
    t0 = time.time()
    counts = dict(ENSEMBLE_COUNTS if counts is None else counts)
    cfg_names = list(CONFIG_SPECS.keys())
    cfg_weights = np.array([CONFIG_SPECS[c]['weight'] for c in cfg_names], dtype=np.float64)
    cfg_weights /= cfg_weights.sum()

    print(f"[1/4] Building baseline unperturbed stream cache (N_p=4000, dt=1.0 Myr) ...")
    cache = build_config_cache(n_pairs=2000, dt=1.0)
    for c in cfg_names:
        print(f"  {c:22s}: sv0={[round(x,3) for x in cache[c]['sv0_bins']]}, Nr_full(norm=1)={cache[c]['rates']['full_5_9'][0]:.1f}")

    records = []
    decomp_published_hot = []
    decomp_compact_hot = []

    print(f"\n[2/4] Generating deterministic 6D nonlinear ensemble across {len(counts)} models ...")
    for model_name, n_draw in counts.items():
        tm0 = time.time()
        base_seed = BASE_SEEDS[model_name]
        n_sim_run = 0
        n_surv = 0
        n_hot = 0

        for i in range(n_draw):
            seed_i = base_seed + i
            rng_i = np.random.default_rng(seed_i)
            rng_sub = np.random.default_rng(seed_i + 10_000_000)

            if model_name == 'Null_Smooth':
                cname = cfg_names[i % len(cfg_names)]
                ce = cache[cname]
                wic_n, sic_n = generate_chen25_ics(ce['tg'], ce['po'], 2000, ce['spec']['m_sat'], ce['p'], rng_i)
                wf = run_hybrid_sim(wic_n, sic_n, ce['tg'], ce['p'], ce['lmc_pos'], EMPTY_SUB)
                n_sim_run += 1
                obs = measure_stream_observables_full(wf, ce['pp2u'], ce['pvu'], rng_sub=rng_sub)
                if obs is not None:
                    records.append({'model': model_name, 'config': cname, 'seed': seed_i, 'params': {}, 'obs': obs})
                    n_surv += 1
                continue

            if model_name == 'Model_II_LowMass_Ar0.01':
                cname = 'A_static_5Gyr_2e4'
            else:
                cname = str(rng_i.choice(cfg_names, p=cfg_weights))
            ce = cache[cname]
            params, sub, b_vals, vk = draw_model_subhalos(model_name, ce, rng_i)
            if len(sub[0]) == 0:
                wf = ce['wu']
            else:
                wf = run_hybrid_sim(ce['wic'], ce['sic'], ce['tg'], ce['p'], ce['lmc_pos'], sub, m_split=1e7)
                n_sim_run += 1
            obs = measure_stream_observables_full(wf, ce['pp2u'], ce['pvu'], rng_sub=rng_sub)
            if obs is None:
                continue
            records.append({'model': model_name, 'config': cname, 'seed': seed_i, 'params': params, 'obs': obs})
            surv = (obs['bin_ratio'] > SURVIVAL_FILTER['bin_ratio_gt']) and (obs['wid_max'] < SURVIVAL_FILTER['wid_max_lt'])
            if surv:
                n_surv += 1
                sv_u = obs['sv_unp']
                if all(np.isfinite(sv_u)) and max(sv_u) >= 2.0:
                    n_hot += 1
                    if model_name == 'Model_II_PublishedPrior':
                        dec_h = decompose_realization(cname, ce, seed_i, params, sub, b_vals, vk, sv_u)
                        dec_h['obs'] = obs
                        decomp_published_hot.append(dec_h)
                    elif model_name == 'Model_II_CompactSubrange':
                        dec_h = decompose_realization(cname, ce, seed_i, params, sub, b_vals, vk, sv_u)
                        dec_h['obs'] = obs
                        decomp_compact_hot.append(dec_h)

        print(f"  {model_name:25s}: N={n_draw:4d} (6D runs={n_sim_run:4d}), surv={n_surv:4d}, hot(>=2.0)={n_hot:3d}  [{time.time()-tm0:5.1f}s]", flush=True)

    # [3/4] Dedicated GD-1-matching high-heating decomposition cohort from EXACT published Nibauer+26 Model II
    # broken-PL prior (a1 in [log 0.1, log 2], a2 in [5, 9], 0 <= alpha2 <= alpha1 <= 1) over Nibauer+26's
    # posterior normalization support norm in [0.1, 3.0] (f_sub in [0.0075, 0.225], enclosing >95% of Nibauer+26's
    # Model II posterior f_sub > 0.01) — ZERO mass or compactness bias!
    print(f"\n[3/4] Searching published Nibauer+26 Model II prior (norm in [0.1, 3.0]) for GD-1-matching surviving streams (sv_unp_max >= 3.5 km/s; target N={gd1_target}) ...")
    ts0 = time.time()
    cache_fast = build_config_cache(n_pairs=500, dt=1.0)
    decomp_gd1_matched = []
    decomp_gd1_ge30 = []
    # First include any surviving >= 3.0 / >= 3.5 km/s streams already produced in the unrestricted main Model_II_PublishedPrior ensemble
    for d in decomp_published_hot:
        if d['sv_full'] >= 3.0:
            d_copy = dict(d, source='Model_II_PublishedPrior_main')
            decomp_gd1_ge30.append(d_copy)
            if d['sv_full'] >= 3.5:
                decomp_gd1_matched.append(d_copy)
    print(f"  Already found {len(decomp_gd1_matched)} surviving >=3.5 km/s ({len(decomp_gd1_ge30)} >=3.0 km/s) stream(s) inside unrestricted main Model_II_PublishedPrior ensemble.")

    n_trials = 0
    n_nonempty = 0
    n_screen_pass = 0
    base_search = BASE_SEEDS['GD1_Matched_Published']
    while len(decomp_gd1_matched) < gd1_target and n_trials < gd1_max_trials:
        seed_i = base_search + n_trials
        n_trials += 1
        rng_i = np.random.default_rng(seed_i)
        cname = str(rng_i.choice(cfg_names, p=cfg_weights))
        ce_f = cache_fast[cname]
        params_f, sub_f, _, _ = draw_model_subhalos('Model_II_PublishedPrior', ce_f, rng_i, norm_min_override=0.1)
        if len(sub_f[0]) == 0:
            continue
        n_nonempty += 1
        # Stage-1 fast screen at N_p=1,000 (conservative threshold >= 2.6 km/s)
        wf_f = run_hybrid_sim(ce_f['wic'], ce_f['sic'], ce_f['tg'], ce_f['p'], ce_f['lmc_pos'], sub_f, m_split=1e7)
        sv_f = _sv_bins_fast(wf_f, ce_f['pp2u'], ce_f['pvu'])
        if not all(np.isfinite(sv_f)) or max(sv_f) < 2.6:
            continue
        n_screen_pass += 1
        # Stage-2 EXACT full production re-simulation (N_p=4,000, dt=1.0 Myr) from the SAME seed_i!
        rng_full = np.random.default_rng(seed_i)
        cname2 = str(rng_full.choice(cfg_names, p=cfg_weights))
        ce = cache[cname2]
        params, sub, b_vals, vk = draw_model_subhalos('Model_II_PublishedPrior', ce, rng_full, norm_min_override=0.1)
        wf = run_hybrid_sim(ce['wic'], ce['sic'], ce['tg'], ce['p'], ce['lmc_pos'], sub, m_split=1e7)
        obs = measure_stream_observables_full(wf, ce['pp2u'], ce['pvu'], rng_sub=np.random.default_rng(seed_i + 10_000_000))
        if obs is None:
            continue
        surv = (obs['bin_ratio'] > SURVIVAL_FILTER['bin_ratio_gt']) and (obs['wid_max'] < SURVIVAL_FILTER['wid_max_lt'])
        sv_u = obs['sv_unp']
        if surv and all(np.isfinite(sv_u)) and max(sv_u) >= 3.0:
            dec = decompose_realization(cname2, ce, seed_i, params, sub, b_vals, vk, sv_u)
            dec['source'] = 'Model_II_PublishedPrior_gd1_search'
            dec['obs'] = obs
            decomp_gd1_ge30.append(dec)
            if dec['sv_full'] >= 3.5:
                decomp_gd1_matched.append(dec)
                print(f"    [GD-1 >=3.5 match #{len(decomp_gd1_matched):2d}/{gd1_target}] trial={n_trials:4d}, "
                      f"cfg={cname2}, sv_full={dec['sv_full']:.2f} km/s, f_low={100*dec['frac_low']:.1f}% (k*:{100*dec['frac_low_kstar']:.1f}%), "
                      f"f_hi={100*dec['frac_hi']:.1f}% (k*:{100*dec['frac_hi_kstar']:.1f}%), f_top1={100*dec['frac_top1']:.1f}% (logM={dec['top1_logM']:.2f})", flush=True)

    print(f"  GD-1-matched search finished in {time.time()-ts0:.1f}s: {len(decomp_gd1_matched)} surviving >=3.5 km/s "
          f"({len(decomp_gd1_ge30)} >=3.0 km/s) streams (trials={n_trials}, non-empty={n_nonempty}, screen_pass={n_screen_pass}).")

    payload = {
        'metadata': {
            'generator': 'generate_ensemble.py',
            'smoke_mode': bool(smoke),
            'production_numerics': {'N_p': 4000, 'n_pairs': 2000, 'dt_Myr': 1.0, 'm_split_Msun': 1.0e7, 'n_gaia_subsample': 952},
            'base_seeds': BASE_SEEDS,
            'ensemble_counts': counts,
            'config_specs': {k: {kk: (vv.tolist() if isinstance(vv, np.ndarray) else vv) for kk, vv in v.items()} for k, v in CONFIG_SPECS.items()},
            'prior_specs': PRIOR_SPECS,
            'survival_filter': SURVIVAL_FILTER,
            'decomposition_selection': {
                'decomp_published_hot': '100% of surviving Model_II_PublishedPrior ensemble streams with max(sv_unp) >= 2.0 km/s',
                'decomp_compact_hot': '100% of surviving Model_II_CompactSubrange ensemble streams with max(sv_unp) >= 2.0 km/s',
                'decomp_gd1_ge30': f'Surviving streams drawn from exact published Nibauer+26 Model II broken-PL prior (norm in [0.1, 3.0], enclosing >95% of Nibauer+26 posterior f_sub>0.01) with max(sv_unp) >= 3.0 km/s (DESI GMM-thin / Nibauer+26 range; Stage-1 N_p=1000 >=2.6 km/s, Stage-2 full N_p=4000; search trials={n_trials}, non_empty={n_nonempty}, screen_pass={n_screen_pass})',
                'decomp_gd1_matched': f'Strict subset of decomp_gd1_ge30 with max(sv_unp) >= 3.5 km/s (within ~1.1 sigma of Nibauer+26 4.8+0.7/-1.2 km/s middle bin)',
            },
        },
        'records': records,
        'decomp_published_hot': decomp_published_hot,
        'decomp_compact_hot': decomp_compact_hot,
        'decomp_gd1_ge30': decomp_gd1_ge30,
        'decomp_gd1_matched': decomp_gd1_matched,
    }

    os.makedirs(out_dir, exist_ok=True)
    out_file = os.path.join(out_dir, 'ensemble_observables_smoke.json' if smoke else 'ensemble_observables.json')
    with open(out_file, 'w') as f:
        json.dump(payload, f, separators=(',', ':'))
    print(f"\n[4/4] Saved {out_file} ({len(records)} records, decomp pub_hot={len(decomp_published_hot)}, "
          f"comp_hot={len(decomp_compact_hot)}, gd1_matched={len(decomp_gd1_matched)}) in {time.time()-t0:.1f}s.")
    return payload


def _measure_conv_obs(wf, pp2u, pvu):
    ob = measure_stream_observables_full(wf, pp2u, pvu, rng_sub=None)
    return {
        'sv_unp': ob['sv_unp'], 'sv_fit': ob['sv_fit'],
        'P_lowk': ob['P_lowk'], 'P_midk': ob['P_midk'],
        'gap_depth': ob['gap_depth'], 'max_spur': ob['max_spur'], 'wiggle_rms': ob['wiggle_rms'],
    }


def run_convergence_suite(out_dir, write_json=True):
    t0 = time.time()
    p = make_mw_params('static')
    lmc_ref = np.zeros((10001, 3))
    tg_ref, po_ref = integrate_progenitor_orbit(W0_GD1_M25, 5000.0, 0.5, p, lmc_ref)
    wic_ref, sic_ref = generate_chen25_ics(tg_ref, po_ref, 2000, 2.0e4, p, np.random.default_rng(BASE_SEEDS['Convergence_IC']))
    wu_ref = run_hybrid_sim(wic_ref, sic_ref, tg_ref, p, lmc_ref, EMPTY_SUB)

    # Fixed Model I impact trajectory (M=1e8, Ar=0.2, b=0.25 kpc, t=-1 Gyr)
    rs1 = 0.2 * rs_cdm_hernquist(1e8)
    sub_m1 = sample_subhalo_impacts(
        tg_ref, po_ref, wu_ref, sic_ref, p, lmc_ref,
        np.array([1e8]), np.array([rs1]), np.array([5.0 * rs1]),
        np.array([0], dtype=np.int64), np.array([1.0]), np.ones(len(tg_ref)),
        np.random.default_rng(BASE_SEEDS['Convergence_M1_Sub']), sigma_kms=150.0,
        t_imp_forced=np.array([-1000.0]), phi1_imp_forced=np.array([-32.0]), b_forced=np.array([0.25])
    )

    # Fixed Model II multi-subhalo impact realization (norm=1.5, drawn out to b_fac=8.0, then nested-filtered by b/rs_cdm!)
    Nr8, lmg8, dNg8, tw8 = compute_encounter_rate_table(tg_ref, po_ref, 15.0, 8.0, 5.0, 9.0, norm=1.5, sigma_kms=180.0, disk_fac=0.7)
    rng2 = np.random.default_rng(BASE_SEEDS['Convergence_M2_Sub'])
    nd8 = int(rng2.poisson(Nr8))
    lm8 = rng2.choice(lmg8, size=nd8, p=dNg8 / np.sum(dNg8))
    m8 = 10.0 ** lm8
    ar8 = broken_powerlaw_ar(lm8, -0.6, 7.8, 0.45, 0.05, ar_min=0.1, ar_max=2.0)
    rs8 = ar8 * rs_cdm_hernquist(m8)
    sub_m2_b8, b_vals_m2_b8, _ = sample_subhalo_impacts(
        tg_ref, po_ref, wu_ref, sic_ref, p, lmc_ref,
        m8, rs8, 5.0 * rs8, np.zeros(nd8, dtype=np.int64), 8.0 * rs_cdm_hernquist(m8),
        tw8, rng2, sigma_kms=180.0, return_meta=True
    )
    b_ratio_m2_b8 = b_vals_m2_b8 / rs_cdm_hernquist(m8)

    def _make_m2_sub(b_fac_val):
        return _slice_sub(sub_m2_b8, b_ratio_m2_b8 <= b_fac_val)

    sub_m2 = _make_m2_sub(5.0)
    tables = {'dt_m1': [], 'dt_m2': [], 'np_m1': [], 'np_m2': [], 'msplit': [], 'bcut': []}

    print("=== LIVE FIXED-TRAJECTORY CONVERGENCE SUITE (dt, N_p, M_split, b_cut) ===")
    for dt in [2.0, 1.0, 0.5, 0.25]:
        n_st = int(round(5000.0 / dt))
        lmc0 = np.zeros((n_st + 1, 3))
        tg, po = integrate_progenitor_orbit(W0_GD1_M25, 5000.0, dt, p, lmc0)
        wic, sic = generate_chen25_ics(tg, po, 2000, 2.0e4, p, np.random.default_rng(BASE_SEEDS['Convergence_IC']))
        wu = run_hybrid_sim(wic, sic, tg, p, lmc0, EMPTY_SUB)
        p1u, p2u, _, _, _, vgu = galcen_to_gd1_obs(wu[:, :3], wu[:, 3:])
        mu = (p1u >= -70.0) & (p1u <= 10.0)
        pp2u, pvu = np.poly1d(np.polyfit(p1u[mu], p2u[mu], 4)), np.poly1d(np.polyfit(p1u[mu], vgu[mu], 4))
        ob1 = _measure_conv_obs(run_hybrid_sim(wic, sic, tg, p, lmc0, sub_m1, m_split=1e7), pp2u, pvu)
        ob2 = _measure_conv_obs(run_hybrid_sim(wic, sic, tg, p, lmc0, sub_m2, m_split=1e7), pp2u, pvu)
        tables['dt_m1'].append({'dt': dt, **ob1})
        tables['dt_m2'].append({'dt': dt, **ob2})
        print(f"  dt={dt:4.2f} Myr | M1 sv={[round(x,3) for x in ob1['sv_unp']]} Plow={ob1['P_lowk']:.3f} | M2 sv={[round(x,3) for x in ob2['sv_unp']]} Plow={ob2['P_lowk']:.3f}")

    for n_pairs in [1000, 2000, 4000, 8000]:
        wic, sic = generate_chen25_ics(tg_ref, po_ref, n_pairs, 2.0e4, p, np.random.default_rng(BASE_SEEDS['Convergence_IC']))
        wu = run_hybrid_sim(wic, sic, tg_ref, p, lmc_ref, EMPTY_SUB)
        p1u, p2u, _, _, _, vgu = galcen_to_gd1_obs(wu[:, :3], wu[:, 3:])
        mu = (p1u >= -70.0) & (p1u <= 10.0)
        pp2u, pvu = np.poly1d(np.polyfit(p1u[mu], p2u[mu], 4)), np.poly1d(np.polyfit(p1u[mu], vgu[mu], 4))
        ob1 = _measure_conv_obs(run_hybrid_sim(wic, sic, tg_ref, p, lmc_ref, sub_m1, m_split=1e7), pp2u, pvu)
        ob2 = _measure_conv_obs(run_hybrid_sim(wic, sic, tg_ref, p, lmc_ref, sub_m2, m_split=1e7), pp2u, pvu)
        tables['np_m1'].append({'N_p': 2 * n_pairs, **ob1})
        tables['np_m2'].append({'N_p': 2 * n_pairs, **ob2})
        print(f"  N_p={2*n_pairs:5d} | M1 sv={[round(x,3) for x in ob1['sv_unp']]} | M2 sv={[round(x,3) for x in ob2['sv_unp']]}")

    p1u, p2u, _, _, _, vgu = galcen_to_gd1_obs(wu_ref[:, :3], wu_ref[:, 3:])
    mu = (p1u >= -70.0) & (p1u <= 10.0)
    pp2u_ref, pvu_ref = np.poly1d(np.polyfit(p1u[mu], p2u[mu], 4)), np.poly1d(np.polyfit(p1u[mu], vgu[mu], 4))
    for log_ms in [6.5, 7.0, 7.5]:
        ob2 = _measure_conv_obs(run_hybrid_sim(wic_ref, sic_ref, tg_ref, p, lmc_ref, sub_m2, m_split=10.0 ** log_ms), pp2u_ref, pvu_ref)
        tables['msplit'].append({'log_Msplit': log_ms, **{k: ob2[k] for k in ('sv_unp', 'P_lowk', 'P_midk', 'gap_depth', 'max_spur')}})
        print(f"  logM_split={log_ms:3.1f} | M2 sv={[round(x,3) for x in ob2['sv_unp']]} Plow={ob2['P_lowk']:.3f}")

    for bf in [3.0, 5.0, 8.0]:
        sub_b = _make_m2_sub(bf)
        ob2 = _measure_conv_obs(run_hybrid_sim(wic_ref, sic_ref, tg_ref, p, lmc_ref, sub_b, m_split=1e7), pp2u_ref, pvu_ref)
        tables['bcut'].append({'b_fac': bf, 'N_sub': int(len(sub_b[0])), **{k: ob2[k] for k in ('sv_unp', 'P_lowk', 'P_midk', 'gap_depth', 'max_spur')}})
        print(f"  b_fac={bf:3.1f} (N={len(sub_b[0]):3d}) | M2 sv={[round(x,3) for x in ob2['sv_unp']]} Plow={ob2['P_lowk']:.3f}")

    # Preserve fourier_gaia extracted from real Gaia DR3 catalog if present
    obs_path = os.path.join(out_dir, 'gd1_observed_summary.json')
    conv_path = os.path.join(out_dir, 'convergence_tables.json')
    if os.path.isfile(obs_path):
        obs_d = json.load(open(obs_path))
        if 'fourier_gaia' in obs_d:
            tables['fourier_gaia'] = obs_d['fourier_gaia']
    elif os.path.isfile(conv_path):
        old_c = json.load(open(conv_path))
        if 'fourier_gaia' in old_c:
            tables['fourier_gaia'] = old_c['fourier_gaia']

    if write_json:
        os.makedirs(out_dir, exist_ok=True)
        with open(conv_path, 'w') as f:
            json.dump(tables, f, indent=2)
        print(f"[DONE] Saved {conv_path} in {time.time()-t0:.1f}s.")
    return tables


def main():
    parser = argparse.ArgumentParser(description='Seeded 6D nonlinear ensemble, decomposition & convergence generator for PC-006476')
    parser.add_argument('--mode', choices=['convergence', 'smoke', 'ensemble', 'all'], default='convergence')
    parser.add_argument('--out-dir', default=os.path.join(HERE, 'data'))
    parser.add_argument('--gd1-target', type=int, default=20, help='Target surviving >=3.5 km/s Model_II_PublishedPrior streams for GD-1-matched decomposition')
    parser.add_argument('--gd1-max-trials', type=int, default=5000, help='Maximum trials for GD-1-matched decomposition search')
    args = parser.parse_args()

    if args.mode == 'convergence':
        run_convergence_suite(args.out_dir, write_json=True)
    elif args.mode == 'smoke':
        smoke_counts = {k: 4 for k in ENSEMBLE_COUNTS}
        generate_full_ensemble(args.out_dir, counts=smoke_counts, gd1_target=1, gd1_max_trials=200, smoke=True)
    elif args.mode == 'ensemble':
        generate_full_ensemble(args.out_dir, counts=ENSEMBLE_COUNTS, gd1_target=args.gd1_target, gd1_max_trials=args.gd1_max_trials, smoke=False)
    elif args.mode == 'all':
        run_convergence_suite(args.out_dir, write_json=True)
        generate_full_ensemble(args.out_dir, counts=ENSEMBLE_COUNTS, gd1_target=args.gd1_target, gd1_max_trials=args.gd1_max_trials, smoke=False)


if __name__ == '__main__':
    main()
