"""Numerical convergence audit for PC-008161 (including one resolution beyond baseline)."""

import json
import os
import numpy as np

from dark_sector_models import solve_growth_ide, compute_sigma8_and_S8, eval_ide_background
from likelihoods import FastCosmoLikelihoods
from run_full_suite import eval_point, D0_REF

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    print("=== Convergence Check 1: Distance quadrature & SN z-grid ===")
    quad_rows = []
    for ngl_lo, ngl_hi in [(16, 24), (32, 48), (64, 96), (128, 192)]:
        lk = FastCosmoLikelihoods(sn_mode='pp1580_MB', z_gl_low=ngl_lo, z_gl_high=ngl_hi)
        if ngl_lo == 16:
            lk.z_grid_low = np.linspace(0.0, lk.z_low_max, 80)
        elif ngl_lo == 32:
            lk.z_grid_low = np.linspace(0.0, lk.z_low_max, 160)
        elif ngl_lo == 64:
            pass  # baseline 220 composite
        else:
            lk.z_grid_low = np.unique(np.concatenate([
                np.linspace(0.0, 0.1, 200),
                np.linspace(0.1, 0.5, 200),
                np.linspace(0.5, lk.z_low_max, 400),
            ]))
        d = lk.evaluate(0.02236, 0.120, 0.703, alpha=0.992, kernel='Qtot', xi=-0.05, w=-1.0,
                        a_on=1.0 / 11.0, cmb_mode='Plc4D', return_details=True)
        row = {'gl_low': ngl_lo, 'gl_high': ngl_hi, 'n_z_low': len(lk.z_grid_low),
               'chi2_cmb': d['chi2_cmb'], 'chi2_bao': d['chi2_bao'], 'chi2_sn': d['chi2_sn'],
               'chi2_tot': d['chi2_tot'], 'I_star': d['I_star']}
        quad_rows.append(row)
        print(f"  GL=({ngl_lo:3d},{ngl_hi:3d}) nz={len(lk.z_grid_low):3d}: c_tot={d['chi2_tot']:.6f} "
              f"(cmb={d['chi2_cmb']:.6f}, bao={d['chi2_bao']:.6f}, sn={d['chi2_sn']:.6f}) I*={d['I_star']:.8f}")

    print("\n=== Convergence Check 2: Linear growth ODE tolerance & a_init ===")
    ode_rows = []
    for presc, w_val, gd in [('geodesic', -1.0, 0.0), ('momentum', -0.90, 0.5), ('fluid', -0.95, 0.0)]:
        xi_v = 0.0 if presc == 'momentum' else 0.05
        # Match D0_ref at the SAME a_init so physical convergence is isolated cleanly!
        for rtol, a_init in [(1e-5, 3e-3), (1e-7, 1e-3), (1e-9, 1e-3), (1e-9, 3e-4)]:
            g_ref_i = solve_growth_ide(0.02237, 0.1200, 0.6736, xi=0.0, w=-1.0,
                                       a_init=a_init, rtol=rtol, atol=rtol * 1e-2)
            g = solve_growth_ide(0.02237, 0.1200, 0.69, kernel='Qde', xi=xi_v, w=w_val,
                                 a_on=1.0 / 11.0, prescription=presc, gamma_drag=gd,
                                 a_init=a_init, rtol=rtol, atol=rtol * 1e-2)
            sb = compute_sigma8_and_S8(g, 0.02237, 0.1200, 0.69, D0_ref=g_ref_i['D0'])
            row = {'prescription': presc, 'rtol': rtol, 'a_init': a_init,
                   'D0_ratio': g['D0'] / g_ref_i['D0'], 'sigma8': sb['sigma8'], 'S8': sb['S8']}
            ode_rows.append(row)
            print(f"  {presc:8s} rtol={rtol:.0e} a_init={a_init:.0e}: D0/D0ref={row['D0_ratio']:.8f} sig8={sb['sigma8']:.6f} S8={sb['S8']:.6f}")

    print("\n=== Convergence Check 3: Multi-start optimization stability ===")
    lk_ref = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    opt_rows = []
    for n_st in [1, 2, 5, 10]:
        r = eval_point(lk_ref, {'alpha': 0.986, 'kernel': 'Qde', 'xi': 0.10, 'w': -1.0,
                                'a_on': 1.0 / 11.0, 'cmb_mode': 'Plc4D'},
                       do_growth=False, do_shape_BS=True, n_starts=n_st)
        row = {'n_starts': n_st, 'chi2_joint': r['chi2_joint'], 'T_PB': r['T_PB'],
               'T_PS': r['T_PS'], 'T_BS': r['T_BS'], 'T_BS_shape': r['T_BS_shape'], 'H0': r['H0']}
        opt_rows.append(row)
        print(f"  n_starts={n_st:2d}: c2_j={r['chi2_joint']:.6f} H0={r['H0']:.4f} "
              f"T_PB={r['T_PB']:.5f} T_PS={r['T_PS']:.5f} T_BS={r['T_BS']:.5f} T_BSs={r['T_BS_shape']:.5f}")

    print("\n=== Convergence Check 4: CPL RK4 step-size convergence (wa != 0) ===")
    rk_rows = []
    ag = np.geomspace(1.0 / 1091.0, 1.0, 50)
    for nrk in [200, 400, 800, 1600]:
        _, Oc, Ode, _, E2 = eval_ide_background(ag, 0.02236, 0.120, 0.70, kernel='Qtot', xi=-0.10, w=-0.85, wa=-0.60, a_on=1.0/11.0, n_rk=nrk)
        rk_rows.append({'n_rk': nrk, 'Oc_star': float(Oc[0]), 'Ode_star': float(Ode[0]), 'E2_star': float(E2[0])})
        print(f"  n_rk={nrk:4d}: Oc(a*)={Oc[0]:.10f} Ode(a*)={Ode[0]:.10f} E2(a*)={E2[0]:.8f}")

    print("\n=== Convergence Check 5: Qc (w=-1, a_on=0, c_EDE=0) candidate convergence ===")
    qc0_rows = []
    for rtol, a_init in [(1e-5, 3e-3), (1e-7, 1e-3), (1e-9, 1e-3), (1e-9, 1.0 / 1091.0), (1e-9, 3e-4)]:
        g_ref_i = solve_growth_ide(0.02237, 0.1200, 0.6736, xi=0.0, w=-1.0,
                                   a_init=a_init, rtol=rtol, atol=rtol * 1e-2,
                                   z_eval=(0.0, 0.38, 0.5, 0.51, 0.698, 1.48))
        g = solve_growth_ide(0.022320, 0.14450, 0.72560, kernel='Qc', xi=-0.02595, w=-1.0,
                             a_on=0.0, prescription='geodesic', a_init=a_init, rtol=rtol, atol=rtol * 1e-2,
                             z_eval=(0.0, 0.38, 0.5, 0.51, 0.698, 1.48))
        sb = compute_sigma8_and_S8(g, 0.022320, 0.12055, 0.72560, D0_ref=g_ref_i['D0'], z_lens=0.5)
        c2f = lk_ref.chi2_fs8(sb['fs8_z'][[1, 3, 4, 5]])
        row = {'rtol': rtol, 'a_init': float(a_init), 'sigma8': sb['sigma8'], 'S8': sb['S8'], 'chi2_fs8': c2f}
        qc0_rows.append(row)
        print(f"  Qc(a_on=0) rtol={rtol:.0e} a_init={a_init:.5f}: sig8={sb['sigma8']:.6f} S8={sb['S8']:.6f} chi2_fs8={c2f:.4f}")

    print("\n=== Convergence Check 6: Two-stage burst (Qc, z_on=30, z_t=17.87) convergence ===")
    burst_rows = []
    for ngl_lo, ngl_hi in [(64, 96), (128, 192)]:
        lk_b = FastCosmoLikelihoods(sn_mode='pp1580_MB', z_gl_low=ngl_lo, z_gl_high=ngl_hi)
        db = lk_b.evaluate(0.02232, 0.1422, 0.7286, alpha=0.94156, kernel='Qc', xi=-0.00003, xi1=-0.32727,
                           z_t=17.87, w=-1.0, a_on=1.0 / 31.0, cmb_mode='Plc4D', return_details=True)
        burst_rows.append({'kind': 'quadrature', 'gl_low': ngl_lo, 'gl_high': ngl_hi,
                           'chi2_tot': db['chi2_tot'], 'I_star': db['I_star']})
        print(f"  Burst quad GL=({ngl_lo:3d},{ngl_hi:3d}): c_tot={db['chi2_tot']:.6f}, I*={db['I_star']:.8f}")
    for rtol, a_init in [(1e-7, 1e-3), (1e-9, 1e-3), (1e-9, 1.0 / 1091.0)]:
        g_ref_i = solve_growth_ide(0.02237, 0.1200, 0.6736, xi=0.0, w=-1.0,
                                   a_init=a_init, rtol=rtol, atol=rtol * 1e-2,
                                   z_eval=(0.0, 0.38, 0.5, 0.51, 0.698, 1.48))
        g = solve_growth_ide(0.02232, 0.1422, 0.7286, kernel='Qc', xi=-0.00003, xi1=-0.32727,
                             z_t=17.87, w=-1.0, a_on=1.0 / 31.0, prescription='geodesic',
                             a_init=a_init, rtol=rtol, atol=rtol * 1e-2,
                             z_eval=(0.0, 0.38, 0.5, 0.51, 0.698, 1.48))
        sb = compute_sigma8_and_S8(g, 0.02232, 0.1208, 0.7286, D0_ref=g_ref_i['D0'], z_lens=0.5)
        c2f = lk_ref.chi2_fs8(sb['fs8_z'][[1, 3, 4, 5]])
        burst_rows.append({'kind': 'growth_ode', 'rtol': rtol, 'a_init': float(a_init),
                           'sigma8': sb['sigma8'], 'S8': sb['S8'], 'chi2_fs8': c2f})
        print(f"  Burst ODE rtol={rtol:.0e} a_init={a_init:.5f}: sig8={sb['sigma8']:.6f} S8={sb['S8']:.6f} chi2_fs8={c2f:.4f}")

    with open(os.path.join(OUT_DIR, 'convergence_results.json'), 'w') as f:
        json.dump({'quadrature': quad_rows, 'growth_ode': ode_rows, 'multistart': opt_rows,
                   'rk4_cpl': rk_rows, 'qc_aon0_growth': qc0_rows, 'two_stage_burst': burst_rows}, f, indent=2)
    print("\nSaved convergence_results.json")


if __name__ == '__main__':
    main()
