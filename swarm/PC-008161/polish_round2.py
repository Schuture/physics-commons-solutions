"""Targeted global-basin polish for any two-stage cells in results_round2_minimax.json
where the single-start seed stayed in a sub-optimal local minimum (~45s on 2 cores)."""
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
from scipy.optimize import minimize

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
if OUT_DIR not in sys.path:
    sys.path.insert(0, OUT_DIR)

from likelihoods import FastCosmoLikelihoods
from run_round2_minimax import fast_max_sig_safe, full_polish, z_to_aon, z_num


def polish_one(job):
    kernel, zlbl, s0 = job
    lk = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    a_on = z_to_aon(zlbl)
    zv = z_num(zlbl)
    key = f"2stage_wm1_Plc4D_c0.00_{kernel}_zon{zlbl}"
    st = {}

    def decode(p):
        a, tau1, xi2, ft = [float(v) for v in p]
        z_t = max(0.05, ft * zv)
        dlna = np.log((1.0 + zv) / (1.0 + z_t))
        if kernel == 'Qde':
            xi1 = (-np.log(1.0 + abs(tau1) * 0.30 * (1.0 + z_t) ** 3) / dlna) if tau1 < 0 else (tau1 / dlna)
        else:
            xi1 = tau1 / dlna
        return a, xi1, xi2, z_t

    def obj(p):
        a, tau1, xi2, ft = [float(v) for v in p]
        if not (0.86 <= a <= 1.03 and -1.8 <= tau1 <= 0.6 and -0.6 <= xi2 <= 0.4 and 0.02 <= ft <= 0.99):
            return 100.0
        a, xi1, xi2, z_t = decode(p)
        return fast_max_sig_safe(lk, {'alpha': a, 'kernel': kernel, 'xi': xi2, 'xi1': xi1, 'z_t': z_t,
                                      'w': -1.0, 'a_on': a_on, 'cmb_mode': 'Plc4D', 'c_ede_wc': 0.0}, st)

    simp = np.array([
        s0,
        [min(1.025, s0[0] + 0.006), s0[1], s0[2], s0[3]],
        [s0[0], s0[1] - 0.03, s0[2], s0[3]],
        [s0[0], s0[1], s0[2] - 0.02, s0[3]],
        [s0[0], s0[1], s0[2], max(0.05, min(0.985, s0[3] - 0.04))],
    ])
    r = minimize(obj, s0, method='Nelder-Mead', options={'initial_simplex': simp, 'xatol': 4e-4, 'fatol': 3e-3, 'maxiter': 32})
    a, xi1, xi2, z_t = decode(r.x)
    kw = {'alpha': a, 'kernel': kernel, 'xi': xi2, 'xi1': xi1, 'z_t': z_t,
          'w': -1.0, 'a_on': a_on, 'cmb_mode': 'Plc4D', 'c_ede_wc': 0.0}
    ev = full_polish(lk, kw, do_shape=True, n_starts=2)
    ev.update({'alpha': a, 'xi1': xi1, 'xi2': xi2, 'xi': xi2, 'z_t': z_t, 'w': -1.0,
               'kernel': kernel, 'z_on': str(zlbl), 'a_on': a_on, 'cmb_mode': 'Plc4D', 'c_ede_wc': 0.0})
    return key, ev


def main():
    t0 = time.time()
    p = os.path.join(OUT_DIR, 'results_round2_minimax.json')
    data = json.load(open(p))
    # Explicit narrow-burst global seeds for any sub-optimal cells in Phase C
    jobs = [
        ('Qc', 300, [0.935, -0.18, -0.012, 0.92]),
        ('Qde', 'z*', [0.935, -0.22, -0.060, 0.27]),
        ('Qde', 30, [0.936, -0.22, 0.0, 0.92]),
        ('Qtot', 300, [0.935, -0.18, -0.012, 0.92]),
        ('Qtot', 100, [0.930, -0.18, -0.012, 0.92]),
        ('Qc', 10, [0.955, -0.16, 0.0, 0.97]),
        ('Qde', 10, [0.965, -0.18, -0.03, 0.95]),
        ('Qtot', 10, [0.960, -0.16, 0.0, 0.97]),
    ]
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(polish_one, j) for j in jobs]
        for f in as_completed(futs):
            k, ev = f.result()
            old = data['phaseC_2stage_wm1'].get(k)
            if old is None or ev['max_sig_full'] < old['max_sig_full']:
                old_v = old['max_sig_full'] if old else 99.0
                data['phaseC_2stage_wm1'][k] = ev
                print(f"[{time.time()-t0:5.1f}s] IMPROVED {k:38s}: {old_v:.3f}s -> {ev['max_sig_full']:.3f}s (a={ev['alpha']:.4f}, xi1={ev['xi1']:+.3f}, xi2={ev['xi2']:+.4f}, zt={ev['z_t']:.2f}, H0={ev['H0']:.2f}, S8={ev['S8']:.3f}, loc={ev.get('S8_local',-1):.3f}, fs8={ev['chi2_fs8']:.2f}, fde*={ev['f_de_early']:.1e}, pk={ev['f_de_peak_hi']:.3f}, cs={ev['chi2_sn_ind']:.2f})", flush=True)
            else:
                print(f"[{time.time()-t0:5.1f}s] KEPT     {k:38s}: {old['max_sig_full']:.3f}s (new={ev['max_sig_full']:.3f}s)", flush=True)
    with open(p, 'w') as f:
        json.dump(data, f, indent=2)
    print(f"Polish done in {time.time()-t0:.1f}s", flush=True)


if __name__ == '__main__':
    main()
