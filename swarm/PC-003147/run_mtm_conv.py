#!/usr/bin/env python3
"""
Targeted 4-run convergence finisher for MTM_ref (96x48, 128x64, dt/2, nu4_lo)
so grid/dt/nu4 refinements (+1 beyond headline 96x48) complete cleanly without
hitting the short 110-160 s wall cap. Updates dns_experiments.json in place.
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from em_drift_fluid_5f import Params5F, EMDriftFluid5F
from run_experiments import OUT_PATH


def worker(args):
    name, pdict, rkw = args
    t0 = time.time()
    p = Params5F(**pdict)
    sim = EMDriftFluid5F(p)
    res = sim.run_steady(**rkw, diag_interval=0.5, verbose=False)
    return {'name': name, 'params': pdict, 'run_kw': rkw, 'wall_s': round(time.time() - t0, 2), 'result': res, 'linear': None}


def main():
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'
    os.environ['NUMBA_NUM_THREADS'] = '1'
    mtm_base = dict(Nx=64, Ny=32, Lx=16*np.pi, Ly=16*np.pi, hat_beta=2.0, hat_mu=0.05,
                    nu=6.0, aT=0.71, s0=0.5, kn=0.5, kTe=5.0, kB=0.0, D2=0.22, D2_psi=0.22, nu4=5e-3, nu4_psi=5e-3)
    jobs = [
        ('D2_MTM_96x48',   {**mtm_base, 'Nx': 96,  'Ny': 48}, dict(t_end=60.0, t_avg=30.0, dt_max=0.02, cfl=0.30, seed=1, amp=5e-2, dt_floor=2e-4, max_steps=25000, wall_limit_s=300.0)),
        ('D2_MTM_128x64',  {**mtm_base, 'Nx': 128, 'Ny': 64}, dict(t_end=60.0, t_avg=30.0, dt_max=0.02, cfl=0.30, seed=1, amp=5e-2, dt_floor=2e-4, max_steps=30000, wall_limit_s=420.0)),
        ('D2_MTM_dt_half', {**mtm_base, 'Nx': 64,  'Ny': 32}, dict(t_end=70.0, t_avg=35.0, dt_max=0.01, cfl=0.15, seed=1, amp=5e-2, dt_floor=2e-4, max_steps=35000, wall_limit_s=240.0)),
        ('D2_MTM_nu4_lo',  {**mtm_base, 'Nx': 64,  'Ny': 32, 'nu4': 2e-3, 'nu4_psi': 2e-3}, dict(t_end=70.0, t_avg=35.0, dt_max=0.02, cfl=0.30, seed=1, amp=5e-2, dt_floor=2e-4, max_steps=25000, wall_limit_s=180.0)),
    ]
    existing = json.load(open(OUT_PATH))
    done = {r['name']: r for r in existing}
    print(f"Running {len(jobs)} MTM convergence refinements on 2 workers...", flush=True)
    with Pool(2) as pool:
        for rec in pool.imap_unordered(worker, jobs):
            done[rec['name']] = rec
            with open(OUT_PATH, 'w') as f:
                json.dump(list(done.values()), f)
            r = rec['result']
            if r['converged']:
                s = r['stats']
                print(f"{rec['name']:18s} ({rec['wall_s']:5.1f}s, st={r['steps']:5d}) | "
                      f"E={s['E_tot']:6.2f} Qe_es={s['Qe_es']:5.2f}+-{s['Qe_es_se']:.2f} "
                      f"Qe_em={s['Qe_em']:5.2f}+-{s['Qe_em_se']:.2f} ff={100*s['flutter_frac']:4.1f}% "
                      f"rMR={s['r_MR_rms']:4.2f} flat={s['flat_T']:.2f} pb={100*s['power_bal_rel']:+.1f}%", flush=True)
            else:
                print(f"{rec['name']:18s} ({rec['wall_s']:5.1f}s) | NOT CONV: {r.get('reason')} t={r.get('t_stop',0):.2f}", flush=True)
    print("CONV FINISHER DONE.", flush=True)


if __name__ == '__main__':
    main()
