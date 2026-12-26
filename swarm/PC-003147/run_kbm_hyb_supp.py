#!/usr/bin/env python3
"""
Targeted supplement for KBM and HYBRID turn-off + ExB shear regimes where D2=0.25
triggered cfl_collapse in the initial suite. Uses stronger physical perpendicular
dissipation D2=0.55 (still << gamma_KBM) and gentler kB so ALL 6 turn-offs and the
ExB shear scan reach crisp, statistically steady turbulence on 2 CPU cores.
Appends/updates records inside submission/PC-003147/data/dns_experiments.json.
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from em_drift_fluid_5f import Params5F, EMDriftFluid5F
from run_experiments import compute_linear_summary, OUT_PATH


def build_supp_jobs():
    # KBM-dominated (kB=0.06, nu=1.5, kTe=2.5, kn=1.0, D2=0.55)
    kbm_s = dict(Nx=64, Ny=32, Lx=16*np.pi, Ly=16*np.pi, hat_beta=2.0, hat_mu=0.05,
                 nu=1.5, aT=0.71, s0=0.5, kn=1.0, kTe=2.5, kB=0.06, D2=0.55, D2_psi=0.55, nu4=1e-2, nu4_psi=1e-2)
    # HYBRID (dominant KBM + unstable subdominant MTM: kB=0.025, nu=6.0, kTe=5.0, kn=0.5, D2=0.45)
    hyb_s = dict(Nx=64, Ny=32, Lx=16*np.pi, Ly=16*np.pi, hat_beta=2.0, hat_mu=0.05,
                 nu=6.0, aT=0.71, s0=0.5, kn=0.5, kTe=5.0, kB=0.025, D2=0.45, D2_psi=0.45, nu4=8e-3, nu4_psi=8e-3)
    jobs = []
    rkw = dict(t_end=60.0, t_avg=30.0, dt_max=0.02, cfl=0.3, seed=1, amp=5e-2, dt_floor=4e-4, max_steps=18000, wall_limit_s=75.0)
    turnoffs = [
        ('full',      {}),
        ('no_zf_phi', {'turnoff_zf_phi': True}),
        ('no_zf_psi', {'turnoff_zf_psi': True}),
        ('no_zf_Te',  {'turnoff_zf_Te': True}),
        ('no_zf_n',   {'turnoff_zf_n': True}),
        ('no_zf_all', {'turnoff_zf_phi': True, 'turnoff_zf_psi': True, 'turnoff_zf_Te': True, 'turnoff_zf_n': True}),
    ]
    for rname, base in [('KBM2', kbm_s), ('HYB2', hyb_s)]:
        for tname, kw in turnoffs:
            jobs.append((f'S_{rname}_{tname}', {**base, **kw}, rkw))
    # Shear scan on HYB2 (tests Sun+26 destabilization & Najlaoui Fig. 13 flutter enhancement!)
    for ve in [0.5, 1.0, 1.8, 2.8]:
        jobs.append((f'S_HYB2_VE{ve:.1f}', {**hyb_s, 'VE': ve}, rkw))
    # KBM2 hat_beta scan (tests Zhang+26 r_MR vs hat_beta!)
    for hb in [0.5, 1.0, 4.0, 8.0]:
        jobs.append((f'S_KBM2_hb{hb:.1f}', {**kbm_s, 'hat_beta': hb}, rkw))
    # HYB2 hat_beta scan + electrostatic control + 96x48 / 128x64 convergence!
    for hb in [0.5, 4.0]:
        jobs.append((f'S_HYB2_hb{hb:.1f}', {**hyb_s, 'hat_beta': hb}, rkw))
    jobs.append(('S_HYB2_ES', {**hyb_s, 'electrostatic': True}, rkw))
    jobs.append(('S_HYB2_96x48', {**hyb_s, 'Nx': 96, 'Ny': 48}, {**rkw, 'wall_limit_s': 110.0}))
    jobs.append(('S_HYB2_128x64', {**hyb_s, 'Nx': 128, 'Ny': 64}, {**rkw, 'wall_limit_s': 160.0}))
    return jobs


def worker(args):
    name, pdict, rkw = args
    t0 = time.time()
    p = Params5F(**pdict)
    sim = EMDriftFluid5F(p)
    res = sim.run_steady(**rkw, diag_interval=0.5, verbose=False)
    lin = compute_linear_summary(p) if ('full' in name or 'hb' in name or 'ES' in name or 'VE' in name) else None
    return {'name': name, 'params': pdict, 'run_kw': rkw, 'wall_s': round(time.time() - t0, 2), 'result': res, 'linear': lin}


def main():
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'
    os.environ['NUMBA_NUM_THREADS'] = '1'
    existing = json.load(open(OUT_PATH)) if os.path.exists(OUT_PATH) else []
    done = {r['name']: r for r in existing}
    jobs = [j for j in build_supp_jobs() if j[0] not in done]
    print(f"Launching {len(jobs)} supplement runs on 2 workers...", flush=True)
    with Pool(2) as pool:
        for rec in pool.imap_unordered(worker, jobs):
            done[rec['name']] = rec
            with open(OUT_PATH, 'w') as f:
                json.dump(list(done.values()), f)
            r = rec['result']
            if r['converged']:
                s = r['stats']
                print(f"[{len(done):2d}] {rec['name']:18s} ({rec['wall_s']:5.1f}s) | "
                      f"E={s['E_tot']:6.2f} Qe_es={s['Qe_es']:6.2f}+-{s['Qe_es_se']:.2f} "
                      f"Qe_em={s['Qe_em']:6.2f}+-{s['Qe_em_se']:.2f} ff={100*s['flutter_frac']:4.1f}% "
                      f"rMR={s['r_MR_rms']:5.2f} flat={s['flat_T']:.2f} pb={100*s['power_bal_rel']:+.1f}%", flush=True)
            else:
                print(f"[{len(done):2d}] {rec['name']:18s} ({rec['wall_s']:5.1f}s) | NOT CONV: {r.get('reason')} t={r.get('t_stop',0):.2f}", flush=True)
    print("SUPPLEMENT DONE.", flush=True)


if __name__ == '__main__':
    main()
