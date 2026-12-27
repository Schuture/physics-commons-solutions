#!/usr/bin/env python3
"""
Independent 38-dimensional full-posterior emcee MCMC cross-check of the
analytic-gradient Laplace marginalization engine (rar_inference.py) on 12
diverse bulge-free SPARC galaxies (200 data points).
"""
import os
import sys
import math
import time
import numpy as np
import emcee

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rar_inference import parse_sparc, build_sparc_galaxies, fit_joint_hierarchical, rar_func


def main():
    t0 = time.time()
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
    df_meta, df_pts = parse_sparc(
        os.path.join(data_dir, 'SPARC_Lelli2016c.mrt'),
        os.path.join(data_dir, 'MassModels_Lelli2016c.mrt'),
    )
    gals_all = build_sparc_galaxies(df_meta, df_pts, q_max=2, inc_min=30.0, max_v_frac=0.10)
    sub = [
        g for g in gals_all
        if (not g['has_bul']) and np.any(g['g_gas_u'] > 0) and np.any(g['g_disk_u'] > 0) and len(g['R']) >= 10
    ][:12]
    print(f'Validating on {len(sub)} bulge-free SPARC galaxies ({sum(len(g["R"]) for g in sub)} pts)...', flush=True)

    fj = fit_joint_hierarchical(sub, kind='simple', n_grid=9)
    print(f"Laplace marginal: a0={fj['a0_mean']:.4f}+/-{fj['a0_sd']:.4f}, sig_int={fj['sig_int_mean']:.4f}+/-{fj['sig_int_sd']:.4f}", flush=True)

    ng = len(sub)
    ndim = 2 + 3 * ng
    mu_mld, sd_mld = -0.72346, 0.24622
    mu_mlg, sd_mlg = -0.005, 0.10

    def log_prob(theta):
        a0, sig = theta[0], theta[1]
        if a0 < 0.1 or a0 > 5.0 or sig < 0.0 or sig > 0.4:
            return -np.inf
        lp = 0.0
        for j, g in enumerate(sub):
            u = theta[2 + 3 * j]
            lmld = theta[2 + 3 * j + 1]
            lmlg = theta[2 + 3 * j + 2]
            if lmld < -4.0 or lmld > 2.0 or lmlg < -2.0 or lmlg > 2.0:
                return -np.inf
            sd_d_eff = math.hypot(sd_mld, g['sig_ln_L'])
            lp += -0.5 * ((u - g['mu_u']) / g['sig_u_lin']) ** 2
            lp += -0.5 * ((lmld - mu_mld) / sd_d_eff) ** 2
            lp += -0.5 * ((lmlg - mu_mlg) / sd_mlg) ** 2
            gb = math.exp(lmlg) * g['g_gas_u'] + math.exp(lmld) * g['g_disk_u']
            if np.any(gb <= 1e-16):
                return -np.inf
            pred = np.log10(rar_func(gb, a0, kind='simple'))
            r = g['log_gobs_nom'] - u - pred
            var = g['sig_log_gobs'] ** 2 + sig ** 2
            lp += -0.5 * float(np.sum(r * r / var + np.log(var)))
        return lp

    nwalkers = 2 * ndim + 4
    rng = np.random.default_rng(42)
    p0 = np.zeros((nwalkers, ndim))
    p0[:, 0] = fj['a0_hat'] + 0.03 * rng.standard_normal(nwalkers)
    p0[:, 1] = np.clip(fj['sig_int_hat'] + 0.005 * rng.standard_normal(nwalkers), 0.005, 0.2)
    for j, g in enumerate(sub):
        gs_row = fj['gal_summary'].iloc[j]
        p0[:, 2 + 3 * j] = gs_row['u_hat'] + 0.02 * rng.standard_normal(nwalkers)
        p0[:, 2 + 3 * j + 1] = math.log(gs_row['mld_hat']) + 0.05 * rng.standard_normal(nwalkers)
        p0[:, 2 + 3 * j + 2] = math.log(gs_row['mlg_hat']) + 0.03 * rng.standard_normal(nwalkers)

    sampler = emcee.EnsembleSampler(nwalkers, ndim, log_prob)
    sampler._random = np.random.RandomState(42)
    sampler.run_mcmc(p0, 3000, progress=False)
    chain = sampler.get_chain(discard=1000, flat=True)
    a0_mc, sig_mc = chain[:, 0], chain[:, 1]
    print(f"emcee MCMC (38D, 3000 steps, acc={np.mean(sampler.acceptance_fraction):.2f}, {time.time()-t0:.1f}s):", flush=True)
    print(f"  a0     = {np.mean(a0_mc):.4f} +/- {np.std(a0_mc):.4f} (diff vs Laplace: {np.mean(a0_mc)-fj['a0_mean']:+.4f})", flush=True)
    print(f"  sig_int= {np.mean(sig_mc):.4f} +/- {np.std(sig_mc):.4f} (diff vs Laplace: {np.mean(sig_mc)-fj['sig_int_mean']:+.4f})", flush=True)


if __name__ == '__main__':
    main()
