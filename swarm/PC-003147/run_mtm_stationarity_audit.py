#!/usr/bin/env python3
"""
Uniform late-time stationarity audit for ALL 12 active MTM runs in dns_ql_db.
In the original t=35..70 suite, C_MTM_nu1.5 was still in linear growth and several
other active MTM runs showed secular power-balance drift (pb = +12%..+33%) or large
h1/h2 bursts (e.g. C_MTM_hb0.5: Qe_em h1=15.40 vs h2=0.36, Qe_es=36.35).
Here we integrate the 11 other active MTM runs to t=180 (C_MTM_hb0.5 to t=220) on
2 cores and combine with C_MTM_nu1.5 (seed1 t=140..280 from nu15_saturation_check.json)
to test:
  1. Late-time stationarity & power balance across the entire active-MTM database
  2. Robustness of the QL4 / QL5 vs regime-switched constant comparison under uniform saturation
  3. Robustness of the MTM r_MR vs hat_beta scaling at late-time stationary saturation
Checkpoints every completed run incrementally to data/mtm_stationarity_audit.json.
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
EX_PATH = os.path.join(DATA_DIR, 'dns_experiments.json')
NU15_PATH = os.path.join(DATA_DIR, 'nu15_saturation_check.json')
OUT_PATH = os.path.join(DATA_DIR, 'mtm_stationarity_audit.json')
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


def run_one(args):
    name, pdict, t_end, t_stat_lo, max_steps, wall_limit_s = args[:6]
    seed = args[6] if len(args) > 6 else 1
    os.environ['OMP_NUM_THREADS'] = '1'
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    os.environ['MKL_NUM_THREADS'] = '1'
    os.environ['NUMBA_NUM_THREADS'] = '1'

    p = Params5F(**pdict)
    sim = EMDriftFluid5F(p)
    dt_max = 0.02; cfl = 0.30; amp = 5e-2; dt_floor = 2e-4; diag_interval = 0.5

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
            return name, {'converged': False, 'reason': 'step_or_wall_limit', 't_stop': float(t), 'steps': steps}
        if steps % 5 == 0:
            um = sim.max_vel(st)
            dt_cfl = cfl * hmin / um
            if dt_cfl < dt_floor:
                return name, {'converged': False, 'reason': 'cfl_collapse', 't_stop': float(t), 'steps': steps}
            dt = min(dt_cap, dt_cfl)
            dt_min_seen = min(dt_min_seen, dt)
        if t + dt > t_end:
            dt = t_end - t
        st = sim.step_rk4(st, dt)
        t += dt; steps += 1
        if not np.all(np.isfinite(st)):
            return name, {'converged': False, 'reason': 'nan_blowup', 't_stop': float(t), 'steps': steps}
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

    return name, {
        'converged': True,
        'params': pdict,
        'wall_s': round(time.time() - t0, 2),
        'steps': steps,
        'dt_min': float(dt_min_seen),
        'windows': {
            'orig_t35_70': window_stats(ts, 35.0, 70.0),
            'late_stationary': window_stats(ts, t_stat_lo, t_end),
        },
        'trace_sparse': ts[::4],  # every 2.0 time units to keep JSON compact
    }


def main():
    os.makedirs(DATA_DIR, exist_ok=True)
    ex = {r['name']: r for r in json.load(open(EX_PATH))}
    active_names = [
        'A_MTM_full', 'C_MTM_hb0.5', 'C_MTM_hb1.0', 'C_MTM_hb4.0',
        'C_MTM_kTe3.0', 'C_MTM_kTe4.0', 'C_MTM_kTe6.5',
        'C_MTM_nu3.0', 'C_MTM_nu12.0', 'C_MTM_s0.3', 'C_MTM_s0.8',
    ]

    runs = {}
    supp = {}
    if os.path.exists(OUT_PATH):
        prev = json.load(open(OUT_PATH))
        runs = prev.get('runs', {})
        supp = prev.get('supplementary_checks', {})
        print(f"Resuming: {len(runs)} main runs, {len(supp)} supp runs cached.", flush=True)

    # Include C_MTM_nu1.5 directly from nu15_saturation_check.json (seed1 t=140..280)
    if os.path.exists(NU15_PATH):
        nu_dat = json.load(open(NU15_PATH))
        s1 = nu_dat['runs']['seed1']
        runs['C_MTM_nu1.5'] = {
            'converged': True,
            'params': s1['params'],
            'source': 'nu15_saturation_check.json seed1 (t=140..280)',
            'windows': {
                'orig_t35_70': s1['windows']['t35_70'],
                'late_stationary': s1['windows']['t140_280'],
            },
        }

    jobs = []
    for nm in active_names:
        if nm in runs and runs[nm].get('converged'):
            continue
        pdict = ex[nm]['params']
        if nm == 'C_MTM_hb0.5':
            jobs.append((nm, pdict, 220.0, 100.0, 90000, 600.0, 1))
        else:
            jobs.append((nm, pdict, 180.0, 80.0, 75000, 480.0, 1))

    t_all = time.time()
    if jobs:
        print(f"Running {len(jobs)} active-MTM late-time stationarity runs on 2 cores...", flush=True)
        with Pool(processes=2) as pool:
            for name, res in pool.imap_unordered(run_one, jobs):
                runs[name] = res
                with open(OUT_PATH, 'w') as f:
                    json.dump({'runs': runs, 'supplementary_checks': supp}, f, indent=2)
                if res['converged']:
                    o = res['windows']['orig_t35_70']
                    s = res['windows']['late_stationary']
                    print(f"  {name:14s} ({res['wall_s']:5.1f}s) | "
                          f"Qe_em: {o['Qe_em']:5.2f} -> {s['Qe_em']:5.2f}+-{s['Qe_em_se']:.2f} [{s['Qe_em_h1']:.2f},{s['Qe_em_h2']:.2f}] | "
                          f"Qe_es: {o['Qe_es']:5.2f} -> {s['Qe_es']:5.2f}+-{s['Qe_es_se']:.2f} | "
                          f"rMR: {o['r_MR_rms']:4.2f} -> {s['r_MR_rms']:4.2f} | pb: {100*o['power_bal_rel']:+5.1f}% -> {100*s['power_bal_rel']:+5.1f}%",
                          flush=True)
                else:
                    print(f"  {name:14s} FAILED: {res}", flush=True)

    # Supplementary checks: extend the two |pb|>20% runs to t=280, plus seed=2 for top-2 flux runs (hb0.5, kTe6.5)
    supp_specs = [
        ('A_MTM_full_t280',   ex['A_MTM_full']['params'],   280.0, 140.0, 120000, 720.0, 1),
        ('C_MTM_nu12_t280',   ex['C_MTM_nu12.0']['params'], 280.0, 140.0, 120000, 720.0, 1),
        ('C_MTM_hb0.5_s2',    ex['C_MTM_hb0.5']['params'],  220.0, 100.0,  90000, 600.0, 2),
        ('C_MTM_kTe6.5_s2',   ex['C_MTM_kTe6.5']['params'], 180.0,  80.0,  75000, 480.0, 2),
    ]
    supp_todo = [j for j in supp_specs if j[0] not in supp or not supp[j[0]].get('converged')]
    if supp_todo:
        print(f"Running {len(supp_todo)} supplementary seed/window checks on 2 cores...", flush=True)
        with Pool(processes=2) as pool:
            for name, res in pool.imap_unordered(run_one, supp_todo):
                supp[name] = res
                with open(OUT_PATH, 'w') as f:
                    json.dump({'runs': runs, 'supplementary_checks': supp}, f, indent=2)
                if res['converged']:
                    s = res['windows']['late_stationary']
                    print(f"  [supp] {name:16s} ({res['wall_s']:5.1f}s) | "
                          f"Qe_em={s['Qe_em']:5.2f}+-{s['Qe_em_se']:.2f} [{s['Qe_em_h1']:.2f},{s['Qe_em_h2']:.2f}] | "
                          f"Qe_es={s['Qe_es']:5.2f}+-{s['Qe_es_se']:.2f} | rMR={s['r_MR_rms']:4.2f} | pb={100*s['power_bal_rel']:+5.1f}%",
                          flush=True)
                else:
                    print(f"  [supp] {name:16s} FAILED: {res}", flush=True)

    with open(OUT_PATH, 'w') as f:
        json.dump({'runs': runs, 'supplementary_checks': supp}, f, indent=2)
    print(f"\nALL DONE ({len(runs)}/12 main + {len(supp)} supp runs) in {(time.time()-t_all)/60:.2f} min -> {OUT_PATH}", flush=True)


if __name__ == '__main__':
    main()
