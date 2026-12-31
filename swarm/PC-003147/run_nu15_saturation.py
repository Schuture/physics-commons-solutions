#!/usr/bin/env python3
"""
Dedicated long-time saturation check for C_MTM_nu1.5 (nu=1.5, kB=0, kTe=5.0, hat_beta=2.0).
In the original t=35..70 suite, C_MTM_nu1.5 had not yet reached turbulent saturation
(E_tot growing from 1.0 to 9.4, Qe_em = 0.543, h1 = 0.06, h2 = 1.01).
Here we integrate:
  - 64x32 seed=1 and seed=2 to t_end=280.0
  - 96x48 seed=1 to t_end=240.0 (grid-convergence check of the stationary plateau)
recording the full diagnostic trace at dt_diag=0.5 and computing window averages over:
  - t=35..70   (reproduces original C_MTM_nu1.5)
  - t=70..140  (reproduces NU15_t140_full in ajay_flattening_check.json)
  - t=140..280 / t=140..240 (extended stationary plateau)
  - t=100..280 / t=100..240 (broad saturated window)
Checkpoints results to data/nu15_saturation_check.json.
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
OUT_PATH = os.path.join(DATA_DIR, 'nu15_saturation_check.json')
sys.path.insert(0, SCRIPT_DIR)
from em_drift_fluid_5f import Params5F, EMDriftFluid5F


def window_stats(ts, t_lo, t_hi):
    rows = [r for r in ts if t_lo - 1e-9 <= r['t'] <= t_hi + 1e-9]
    keys = ['Qe_es', 'Qe_em', 'Qe_tot', 'P_drive', 'D_coll', 'D_hyp', 'E_tot', 'flat_T', 'r_MR_rms', 'bx_rms', 'phi_rms']
    stats = {'t_lo': t_lo, 't_hi': t_hi, 'n_samples': len(rows)}
    for k in keys:
        vals = np.array([r[k] for r in rows], dtype=float)
        stats[k] = float(np.mean(vals))
        bs = np.array_split(vals, 4)
        bmeans = np.array([np.mean(b) for b in bs])
        stats[k + '_se'] = float(np.std(bmeans, ddof=1) / np.sqrt(4))
        mid = len(vals) // 2
        stats[k + '_h1'] = float(np.mean(vals[:mid]))
        stats[k + '_h2'] = float(np.mean(vals[mid:]))
    stats['power_bal_rel'] = float((stats['P_drive'] - stats['D_coll'] - stats['D_hyp']) / max(abs(stats['P_drive']), 1e-12))
    stats['flutter_frac'] = float(stats['Qe_em'] / max(abs(stats['Qe_tot']), 1e-12))
    return stats


def run_case(args):
    key, nx, ny, seed, t_end, max_steps, wall_limit_s = args
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'
    os.environ['NUMBA_NUM_THREADS'] = '1'

    pdict = dict(Nx=nx, Ny=ny, Lx=16*np.pi, Ly=16*np.pi, hat_beta=2.0, hat_mu=0.05,
                 nu=1.5, aT=0.71, s0=0.5, kn=0.5, kTe=5.0, kB=0.0,
                 D2=0.22, D2_psi=0.22, nu4=5e-3, nu4_psi=5e-3)
    p = Params5F(**pdict)
    sim = EMDriftFluid5F(p)
    dt_max = 0.02; cfl = 0.30; amp = 5e-2; dt_floor = 2e-4
    diag_interval = 0.5

    t0 = time.time()
    rng = np.random.default_rng(seed)
    st = np.zeros((5, p.Nx, p.Ny // 2 + 1), dtype=complex)
    for f in range(5):
        fh = np.fft.rfft2(rng.normal(size=(p.Nx, p.Ny)) * amp)
        fh *= ((sim.k2 > 0) & (sim.k2 <= 1.5))
        st[f] = fh
    st = sim.apply_turnoffs(st)

    dx = p.Lx / p.Nx; dy = p.Ly / p.Ny; hmin = min(dx, dy)
    kxmax = (p.Nx // 3) * (2.0 * np.pi / p.Lx)
    kymax = (p.Ny // 3) * (2.0 * np.pi / p.Ly)
    k2max = kxmax**2 + kymax**2
    lam_diff = max(p.D2 * k2max + p.nu4 * k2max**2, p.D2_psi * k2max + p.nu4_psi * k2max**2,
                   sim.r11 / max(p.hat_mu, 1e-6), sim.r22 / max(sim.mq, 1e-6))
    dt_cap = min(dt_max, 2.0 / max(lam_diff, 1e-6))

    t = 0.0; next_diag = diag_interval; steps = 0; dt_min_seen = dt_max
    ts = []
    while t < t_end - 1e-12:
        if steps >= max_steps or (time.time() - t0) > wall_limit_s:
            return key, {'converged': False, 'reason': 'step_or_wall_limit', 't_stop': float(t), 'steps': steps}
        if steps % 5 == 0:
            um = sim.max_vel(st)
            dt_cfl = cfl * hmin / um
            if dt_cfl < dt_floor:
                return key, {'converged': False, 'reason': 'cfl_collapse', 't_stop': float(t), 'steps': steps}
            dt = min(dt_cap, dt_cfl)
            dt_min_seen = min(dt_min_seen, dt)
        if t + dt > t_end:
            dt = t_end - t
        st = sim.step_rk4(st, dt)
        t += dt; steps += 1
        if not np.all(np.isfinite(st)):
            return key, {'converged': False, 'reason': 'nan_blowup', 't_stop': float(t), 'steps': steps}
        if t >= next_diag - 1e-12 or t >= t_end - 1e-12:
            d = sim.diagnostics(st)
            ts.append({
                't': float(t), 'E_tot': float(d['E_tot']),
                'Qe_es': float(d['Qe_es']), 'Qe_em': float(d['Qe_em']), 'Qe_tot': float(d['Qe_tot']),
                'P_drive': float(d['P_drive']), 'D_coll': float(d['D_coll']), 'D_hyp': float(d['D_hyp']),
                'flat_T': float(d['flat_T']), 'r_MR_rms': float(d['r_MR_rms']),
                'bx_rms': float(d['bx_rms']), 'phi_rms': float(d['phi_rms']),
            })
            next_diag += diag_interval

    windows = {
        't35_70':   window_stats(ts, 35.0, 70.0),
        't70_140':  window_stats(ts, 70.0, 140.0),
        f't140_{int(t_end)}': window_stats(ts, 140.0, t_end),
        f't100_{int(t_end)}': window_stats(ts, 100.0, t_end),
    }
    return key, {
        'converged': True,
        'seed': seed,
        'params': pdict,
        'wall_s': round(time.time() - t0, 2),
        'steps': steps,
        'dt_min': float(dt_min_seen),
        'windows': windows,
        'trace': ts,
    }


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    t_all = time.time()
    jobs = [
        ('seed1',      64, 32, 1, 280.0,  80000, 600.0),
        ('seed2',      64, 32, 2, 280.0,  80000, 600.0),
        ('grid_96x48', 96, 48, 1, 240.0, 120000, 900.0),
    ]
    runs = {}
    if os.path.exists(OUT_PATH):
        prev = json.load(open(OUT_PATH))
        runs = prev.get('runs', {})
        print(f"Resuming: {sorted(runs.keys())} already cached.", flush=True)
    todo = [j for j in jobs if j[0] not in runs or not runs[j[0]].get('converged')]
    if todo:
        print(f"Running {len(todo)} C_MTM_nu1.5 saturation job(s) on up to 2 cores: {[j[0] for j in todo]}", flush=True)
        with Pool(processes=min(2, len(todo))) as pool:
            for key, res in pool.imap_unordered(run_case, todo):
                runs[key] = res
                if res['converged']:
                    print(f"\n--- {key} ({res['wall_s']:.1f}s, steps={res['steps']}) ---", flush=True)
                    for wname, st in res['windows'].items():
                        print(f"  {wname:9s}: E={st['E_tot']:6.1f} [{st['E_tot_h1']:5.1f},{st['E_tot_h2']:5.1f}] | "
                              f"Qe_es={st['Qe_es']:5.2f}+-{st['Qe_es_se']:.2f} | "
                              f"Qe_em={st['Qe_em']:5.2f}+-{st['Qe_em_se']:.2f} [{st['Qe_em_h1']:.2f},{st['Qe_em_h2']:.2f}] | "
                              f"ff={100*st['flutter_frac']:4.1f}% pb={100*st['power_bal_rel']:+5.1f}%", flush=True)
                else:
                    print(f"{key} FAILED: {res}", flush=True)

    pooled = {}
    if runs['seed1']['converged'] and runs['seed2']['converged']:
        for wname in ['t70_140', 't140_280', 't100_280']:
            s1 = runs['seed1']['windows'][wname]
            s2 = runs['seed2']['windows'][wname]
            qe_em = 0.5 * (s1['Qe_em'] + s2['Qe_em'])
            qe_em_se = 0.5 * float(np.hypot(s1['Qe_em_se'], s2['Qe_em_se']))
            qe_es = 0.5 * (s1['Qe_es'] + s2['Qe_es'])
            qe_es_se = 0.5 * float(np.hypot(s1['Qe_es_se'], s2['Qe_es_se']))
            qe_tot = 0.5 * (s1['Qe_tot'] + s2['Qe_tot'])
            pooled[wname] = {
                'Qe_es': qe_es, 'Qe_es_se': qe_es_se,
                'Qe_em': qe_em, 'Qe_em_se': qe_em_se,
                'Qe_tot': qe_tot,
                'flutter_frac': qe_em / max(abs(qe_tot), 1e-12),
                'pb_s1': s1['power_bal_rel'], 'pb_s2': s2['power_bal_rel'],
            }
        print("\n=== POOLED 2-SEED C_MTM_nu1.5 SATURATION SUMMARY ===", flush=True)
        for wname, st in pooled.items():
            print(f"  {wname:9s}: Qe_es={st['Qe_es']:5.2f}+-{st['Qe_es_se']:.2f}, "
                  f"Qe_em={st['Qe_em']:5.2f}+-{st['Qe_em_se']:.2f}, ff={100*st['flutter_frac']:4.1f}%, "
                  f"pb=[{100*st['pb_s1']:+.1f}%, {100*st['pb_s2']:+.1f}%]", flush=True)

    out = {'runs': runs, 'pooled_2seed': pooled}
    with open(OUT_PATH, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {OUT_PATH} in {time.time()-t_all:.1f}s.", flush=True)


if __name__ == '__main__':
    main()
