#!/usr/bin/env python3
"""
Master checkpointed DNS experiment suite for PC-003147 (MAX 2 CPU cores/procs).
Runs:
  A) Numerical turn-offs across MTM, KBM, and HYBRID regimes (18 runs)
  B) Equilibrium ExB flow-shear scan on HYBRID & MTM (8 runs; tests Sun+26 & Najlaoui Fig. 13)
  C) Parameter database for mode-specific 2-channel QL saturation closure (16 runs + linear spectra)
  D) Convergence suite: grid (64x32, 96x48, 128x64, 192x96), box, CFL/dt, nu4, seed (10 runs)

Saves every completed run incrementally to submission/PC-003147/data/dns_experiments.json.
"""
import json, os, sys, time
from dataclasses import asdict
from multiprocessing import Pool
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from em_drift_fluid_5f import Params5F, EMDriftFluid5F

OUT_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'dns_experiments.json')


def compute_linear_summary(p: Params5F):
    sim = EMDriftFluid5F(p)
    ky_grid = [0.125, 0.25, 0.375, 0.50, 0.625, 0.75, 1.00, 1.25]
    spectra = []
    for ky in ky_grid:
        ms = sim.linear_eigenmodes(ky, n_harmonics=14, top_k=6)['modes']
        dom = ms[0]
        mtm_list = [m for m in ms if m['mode_type'] == 'MTM' and m['gamma'] > 0]
        kbm_list = [m for m in ms if m['mode_type'] == 'KBM' and m['gamma'] > 0]
        spectra.append({
            'ky': ky,
            'dom': dom,
            'best_mtm': mtm_list[0] if mtm_list else None,
            'best_kbm': kbm_list[0] if kbm_list else None,
        })
    return spectra


def build_jobs():
    # Base parameter sets (D2=0.22..0.25 gives crisp stationary turbulence on 2 cores!)
    mtm_base = dict(Nx=64, Ny=32, Lx=16*np.pi, Ly=16*np.pi, hat_beta=2.0, hat_mu=0.05,
                    nu=6.0, aT=0.71, s0=0.5, kn=0.5, kTe=5.0, kB=0.0, D2=0.22, D2_psi=0.22, nu4=5e-3, nu4_psi=5e-3)
    kbm_base = dict(Nx=64, Ny=32, Lx=16*np.pi, Ly=16*np.pi, hat_beta=2.0, hat_mu=0.05,
                    nu=1.5, aT=0.71, s0=0.5, kn=1.0, kTe=2.5, kB=0.10, D2=0.25, D2_psi=0.25, nu4=5e-3, nu4_psi=5e-3)
    hyb_base = dict(Nx=64, Ny=32, Lx=16*np.pi, Ly=16*np.pi, hat_beta=2.0, hat_mu=0.05,
                    nu=6.0, aT=0.71, s0=0.5, kn=0.5, kTe=5.0, kB=0.04, D2=0.25, D2_psi=0.25, nu4=5e-3, nu4_psi=5e-3)

    jobs = []
    # Group A: Turn-off experiments (3 regimes x 6 variants)
    turnoffs = [
        ('full',      {}),
        ('no_zf_phi', {'turnoff_zf_phi': True}),
        ('no_zf_psi', {'turnoff_zf_psi': True}),
        ('no_zf_Te',  {'turnoff_zf_Te': True}),
        ('no_zf_n',   {'turnoff_zf_n': True}),
        ('no_zf_all', {'turnoff_zf_phi': True, 'turnoff_zf_psi': True, 'turnoff_zf_Te': True, 'turnoff_zf_n': True}),
    ]
    for rname, base in [('MTM', mtm_base), ('KBM', kbm_base), ('HYB', hyb_base)]:
        for tname, kw in turnoffs:
            jobs.append((f'A_{rname}_{tname}', {**base, **kw}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=75.0, max_steps=15000)))

    # Group B: Equilibrium ExB flow-shear scan (HYB and MTM)
    for ve in [0.4, 0.8, 1.4, 2.2, 3.2]:
        jobs.append((f'B_HYB_VE{ve:.1f}', {**hyb_base, 'VE': ve}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=75.0, max_steps=15000)))
    for ve in [0.6, 1.4, 2.5]:
        jobs.append((f'B_MTM_VE{ve:.1f}', {**mtm_base, 'VE': ve}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=75.0, max_steps=15000)))

    # Group C: Parameter database across MTM, HYBRID, KBM (with linear spectra!)
    c_specs = [
        ('C_MTM_hb0.5',  {**mtm_base, 'hat_beta': 0.5}),
        ('C_MTM_hb1.0',  {**mtm_base, 'hat_beta': 1.0}),
        ('C_MTM_hb4.0',  {**mtm_base, 'hat_beta': 4.0}),
        ('C_MTM_nu1.5',  {**mtm_base, 'nu': 1.5}),
        ('C_MTM_nu3.0',  {**mtm_base, 'nu': 3.0}),
        ('C_MTM_nu12.0', {**mtm_base, 'nu': 12.0}),
        ('C_MTM_kTe3.0', {**mtm_base, 'kTe': 3.0}),
        ('C_MTM_kTe4.0', {**mtm_base, 'kTe': 4.0}),
        ('C_MTM_kTe6.5', {**mtm_base, 'kTe': 6.5}),
        ('C_MTM_aT0.0',  {**mtm_base, 'aT': 0.0}),
        ('C_HYB_kB0.02', {**hyb_base, 'kB': 0.02}),
        ('C_HYB_kB0.06', {**hyb_base, 'kB': 0.06}),
        ('C_HYB_hb0.5',  {**hyb_base, 'hat_beta': 0.5}),
        ('C_HYB_hb4.0',  {**hyb_base, 'hat_beta': 4.0}),
        ('C_HYB_ES',     {**hyb_base, 'electrostatic': True}),
        ('C_KBM_kB0.15', {**kbm_base, 'kB': 0.15}),
        ('C_KBM_hb0.5',  {**kbm_base, 'hat_beta': 0.5}),
        ('C_KBM_hb4.0',  {**kbm_base, 'hat_beta': 4.0}),
        ('C_MTM_s0.3',   {**mtm_base, 's0': 0.3}),
        ('C_MTM_s0.8',   {**mtm_base, 's0': 0.8}),
    ]
    for name, pp in c_specs:
        jobs.append((name, pp, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=75.0, max_steps=15000)))

    # Group D: Rigorous convergence suite (with refinement BEYOND headline 96x48!)
    d_specs = [
        ('D_MTM_96x48',   {**mtm_base, 'Nx': 96,  'Ny': 48}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=110.0, max_steps=18000)),
        ('D_MTM_128x64',  {**mtm_base, 'Nx': 128, 'Ny': 64}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=160.0, max_steps=20000)),
        ('D_MTM_192x96',  {**mtm_base, 'Nx': 192, 'Ny': 96}, dict(t_end=60.0, t_avg=30.0, dt_max=0.015, cfl=0.25, seed=1, amp=5e-2, wall_limit_s=240.0, max_steps=20000)),
        ('D_MTM_dt_half', {**mtm_base, 'Nx': 96,  'Ny': 48}, dict(t_end=70.0, t_avg=35.0, dt_max=0.01, cfl=0.15, seed=1, amp=5e-2, wall_limit_s=140.0, max_steps=22000)),
        ('D_MTM_L12pi',   {**mtm_base, 'Nx': 48,  'Ny': 24, 'Lx': 12*np.pi, 'Ly': 12*np.pi}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=75.0, max_steps=15000)),
        ('D_MTM_L24pi',   {**mtm_base, 'Nx': 96,  'Ny': 48, 'Lx': 24*np.pi, 'Ly': 24*np.pi}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=120.0, max_steps=18000)),
        ('D_MTM_nu4_lo',  {**mtm_base, 'Nx': 96,  'Ny': 48, 'nu4': 2e-3, 'nu4_psi': 2e-3}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=120.0, max_steps=18000)),
        ('D_MTM_seed2',   {**mtm_base, 'Nx': 64,  'Ny': 32}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=2, amp=5e-2, wall_limit_s=75.0, max_steps=15000)),
        ('D_HYB_96x48',   {**hyb_base, 'Nx': 96,  'Ny': 48}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=110.0, max_steps=18000)),
        ('D_HYB_128x64',  {**hyb_base, 'Nx': 128, 'Ny': 64}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, wall_limit_s=160.0, max_steps=20000)),
    ]
    jobs.extend(d_specs)
    return jobs


def worker(args):
    name, pdict, rkw = args
    t0 = time.time()
    p = Params5F(**pdict)
    sim = EMDriftFluid5F(p)
    res = sim.run_steady(**rkw, diag_interval=0.5, verbose=False)
    lin = None
    if name.startswith(('C_', 'A_MTM_full', 'A_KBM_full', 'A_HYB_full', 'B_')):
        lin = compute_linear_summary(p)
    wall = time.time() - t0
    rec = {'name': name, 'params': pdict, 'run_kw': rkw, 'wall_s': round(wall, 2), 'result': res, 'linear': lin}
    return rec


def main():
    os.makedirs(os.path.dirname(OUT_PATH), exist_ok=True)
    # Force single-thread BLAS inside each worker so Pool(2) uses MAX 2 CPU cores!
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'
    os.environ['NUMBA_NUM_THREADS'] = '1'

    done = {}
    if os.path.exists(OUT_PATH):
        try:
            existing = json.load(open(OUT_PATH))
            done = {r['name']: r for r in existing}
            print(f"Resuming: {len(done)} runs already on disk.", flush=True)
        except Exception:
            done = {}

    jobs = [j for j in build_jobs() if j[0] not in done]
    print(f"Launching {len(jobs)} DNS runs on 2 workers (MAX 2 cores)...", flush=True)
    t_all = time.time()
    with Pool(processes=2) as pool:
        for rec in pool.imap_unordered(worker, jobs):
            done[rec['name']] = rec
            # Incremental checkpoint after every run!
            with open(OUT_PATH, 'w') as f:
                json.dump(list(done.values()), f)
            r = rec['result']
            if r['converged']:
                s = r['stats']
                print(f"[{len(done):2d}] {rec['name']:18s} ({rec['wall_s']:5.1f}s) | "
                      f"E={s['E_tot']:6.2f} Qe_es={s['Qe_es']:6.2f}+-{s['Qe_es_se']:.2f} "
                      f"Qe_em={s['Qe_em']:6.2f}+-{s['Qe_em_se']:.2f} ff={100*s['flutter_frac']:4.1f}% "
                      f"rMR={s['r_MR_rms']:4.2f} flat={s['flat_T']:.2f} pb={100*s['power_bal_rel']:+.1f}%", flush=True)
            else:
                print(f"[{len(done):2d}] {rec['name']:18s} ({rec['wall_s']:5.1f}s) | NOT CONVERGED: {r.get('reason')} t={r.get('t_stop',0):.2f}", flush=True)
    print(f"ALL DONE: {len(done)} runs in {(time.time()-t_all)/60:.2f} min.", flush=True)


if __name__ == '__main__':
    main()
