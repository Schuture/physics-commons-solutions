#!/usr/bin/env python3
"""Adiabatic continuity scan in t/U for Hofstadter-Bose-Hubbard BIQH plateaus (nu=2, nu*=2).

Uses TeNPy iDMRG on compact_y gauge (Lx=1 at q=6, Ly=6), warm-starting sequentially from U=inf
(embedded in Nmax=2 basis) through decreasing U, measuring:
  - energy per site E(U),
  - correlation length xi_x(U) = correlation_length() / Ly,
  - double occupancy <n(n-1)/2>,
  - Rényi entropies S_vn, S_2, S_5, S_inf,
  - exact fidelity overlap per column |<psi(U_k)|psi(U_{k+1})>| via psi.overlap(psi_prev),
  - exact overlap per column with the U=inf hard-core reference state |<psi_hc|psi(U)>|,
  - finite-difference fidelity susceptibility chi_F = -2 ln|<psi(U_k)|psi(U_{k+1})>| / (d(t/U))^2,
  - low-lying entanglement spectrum by charge sector Q_L.
"""
import argparse
import json
import os
import time
import numpy as np

from hbh_idmrg import build_model, make_init_product_state, renyi_entropies
from tenpy.algorithms import dmrg


def run_scan(p, q, Ly, n_num, n_den, U_list, chi=400, Nmax=2, max_sweeps=16, out_path=None):
    t0 = time.time()
    # Use U=500 as well-conditioned near-hard-core reference inside Nmax=2 (docc ~ 4e-6, ov_hc > 0.9998)
    M0, Lx = build_model(p, q, Ly, n_num, n_den, 500.0, Nmax, gauge='compact_y')
    psi_hc = make_init_product_state(M0.lat, Lx, Ly, n_num, n_den, Nmax, seed=0)
    eng0 = dmrg.TwoSiteDMRGEngine(psi_hc, M0, {
        'mixer': True, 'mixer_params': {'amplitude': 1e-4, 'decay': 2.0, 'disable_after': 6},
        'trunc_params': {'chi_max': chi, 'svd_min': 1e-10},
        'max_E_err': 1e-8, 'max_S_err': 1e-4, 'N_sweeps_check': 2,
        'max_sweeps': max_sweeps, 'min_sweeps': 2,
        'lanczos_params': {'N_min': 2, 'N_max': 12},
    })
    E_hc, psi_hc = eng0.run()
    n0 = psi_hc.expectation_value('N'); nn0 = psi_hc.expectation_value('NN')
    docc0 = float(0.5 * np.mean(nn0 - n0))
    print(f"[ref U=500] E={E_hc:.10f} xi_x={psi_hc.correlation_length()/Ly:.4f} docc={docc0:.6f}", flush=True)

    psi_prev = psi_hc.copy()
    lam_prev = 1.0 / 500.0
    records = []
    for U in U_list:
        tu = time.time()
        lam = 1.0 / U
        M, _ = build_model(p, q, Ly, n_num, n_den, U, Nmax, gauge='compact_y')
        psi = psi_prev.copy()
        eng = dmrg.TwoSiteDMRGEngine(psi, M, {
            'mixer': False,
            'trunc_params': {'chi_max': chi, 'svd_min': 1e-10},
            'max_E_err': 1e-8, 'max_S_err': 1e-4, 'N_sweeps_check': 2,
            'max_sweeps': max(10, max_sweeps // 2), 'min_sweeps': 2,
            'lanczos_params': {'N_min': 2, 'N_max': 12},
        })
        E, psi = eng.run()
        S_col = renyi_entropies(psi.get_SL(0))
        xi_x = float(psi.correlation_length() / Ly)
        n_exp = psi.expectation_value('N')
        nn_exp = psi.expectation_value('NN')
        docc = float(0.5 * np.mean(nn_exp - n_exp))
        n_std = float(np.std(n_exp))
        tr = float(max(eng.sweep_stats['max_trunc_err'][-2:]))
        # Mixed transfer matrix overlap per unit cell (Lx*Ly sites)
        ov_hc = float(abs(psi_hc.overlap(psi)))
        ov_prev = float(abs(psi_prev.overlap(psi)))
        dlam = lam - lam_prev
        chi_F = float(-2.0 * np.log(max(ov_prev, 1e-300)) / (dlam ** 2 * Lx * Ly)) if dlam > 0 else 0.0
        # Top entanglement levels in lowest 3 charge sectors
        es0 = psi.entanglement_spectrum(by_charge=True)[0]
        top_q = {}
        for qv, vals in es0:
            if len(vals) > 0 and vals[0] < 6.0:
                top_q[str(int(qv[0]))] = [round(float(v), 5) for v in vals[:4]]
        rec = {
            'U': float(U), 't_over_U': float(lam), 'E': float(E),
            'xi_x': xi_x, 'double_occ': docc, 'n_std': n_std,
            'trunc_err': tr, 'S': S_col,
            'ov_hc_per_uc': ov_hc, 'ov_hc_per_site': float(ov_hc ** (1.0 / (Lx * Ly))),
            'ov_prev_per_uc': ov_prev, 'chi_F_per_site': chi_F,
            'avg_Q_bond0': float(psi.average_charge(bond=0)[0]),
            'var_Q_bond0': float(psi.charge_variance(bond=0)[0]),
            'top_es_by_q': top_q, 'elapsed_s': round(time.time() - tu, 2),
        }
        records.append(rec)
        print(f"[U={U:6.1f} t/U={lam:.5f}] E={E:.8f} xi_x={xi_x:.3f} docc={docc:.5f} "
              f"S=[{S_col['S_vn']:.4f},{S_col['S_inf']:.4f}] ov_hc={ov_hc:.6f} chi_F={chi_F:.3f} tr={tr:.1e} t={rec['elapsed_s']:.1f}s",
              flush=True)
        psi_prev = psi
        lam_prev = lam

        if out_path is not None:
            out = {
                'params': {'p': p, 'q': q, 'Ly': Ly, 'Lx': Lx, 'n_num': n_num, 'n_den': n_den,
                           'nu': (n_num/n_den)/(p/q), 'nu_star': (1-n_num/n_den)/(p/q),
                           'chi': chi, 'Nmax': Nmax, 'U_ref': 500.0, 'E_ref_U500': float(E_hc), 'docc_ref_U500': docc0},
                'scan': records,
                'total_elapsed_s': round(time.time() - t0, 2),
            }
            os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
            with open(out_path, 'w') as f:
                json.dump(out, f, indent=2)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--p', type=int, default=1)
    ap.add_argument('--q', type=int, default=6)
    ap.add_argument('--Ly', type=int, default=6)
    ap.add_argument('--n-num', type=int, default=1)
    ap.add_argument('--n-den', type=int, default=3)
    ap.add_argument('--chi', type=int, default=400)
    ap.add_argument('--Nmax', type=int, default=2)
    ap.add_argument('--U-list', type=str, default='200,100,70,50,35,25,18,12,8')
    ap.add_argument('--out', type=str, required=True)
    args = ap.parse_args()
    U_list = [float(x) for x in args.U_list.split(',')]
    run_scan(args.p, args.q, args.Ly, args.n_num, args.n_den, U_list,
             chi=args.chi, Nmax=args.Nmax, out_path=args.out)


if __name__ == '__main__':
    main()
