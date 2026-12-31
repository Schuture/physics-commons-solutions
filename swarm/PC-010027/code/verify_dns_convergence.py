"""
Reproduces the turbulent DNS integrator (IF-AB3 vs Wray RK3) and fluid+particle
timestep-halving (dt = 0.006 -> 0.003) convergence checks in Section 4 of PC-010027.

Outputs:
  data/dns_solver_convergence.json

Usage:
  NUMBA_NUM_THREADS=2 OMP_NUM_THREADS=2 \
    python3 code/verify_dns_convergence.py --work-dir dns_dt_check
"""

import argparse
import json
import math
import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
if SCRIPT_DIR not in sys.path:
    sys.path.insert(0, SCRIPT_DIR)

import numpy as np
from hit_dns_solver import HITDNSSolver, run_simulation
from analyze_dns import analyze_run


def main():
    default_data = os.path.normpath(os.path.join(SCRIPT_DIR, '..', 'data'))
    parser = argparse.ArgumentParser()
    parser.add_argument('--dns-json', default=os.path.join(default_data, 'dns_analysis_all11.json'))
    parser.add_argument('--work-dir', default='dns_dt_check')
    parser.add_argument('--out', default=os.path.join(default_data, 'dns_solver_convergence.json'))
    parser.add_argument('--threads', type=int, default=2)
    args = parser.parse_args()

    # 1) 1-tau_eta turbulent snapshot test: IF-AB3 vs Wray RK3 against Wray RK3 dt=0.0015
    base = HITDNSSolver(N=64, nu=0.03, eps_inj=0.5, dt=0.006, seed=1032,
                        threads=args.threads, integrator='if_ab3')
    for _ in range(400):
        base.step_fluid()
    snap = [a.copy() for a in base.u_hat]
    base.close()

    def advance_from_snap(dt_v, integ, T_test=0.24):
        s = HITDNSSolver(N=64, nu=0.03, eps_inj=0.5, dt=dt_v, seed=1032,
                         threads=args.threads, integrator=integ)
        for c in range(3):
            s.u_hat[c][:] = snap[c]
        nsteps = int(round(T_test / dt_v))
        for _ in range(nsteps):
            s.step_fluid()
        out = [a.copy() for a in s.u_hat]
        E, eps = s.compute_energy_dissipation()
        s.close()
        return out, E, eps

    u_ref, E_ref, eps_ref = advance_from_snap(0.0015, 'wray_rk3')
    norm_ref = math.sqrt(sum(float(np.sum(np.abs(u_ref[c]) ** 2)) for c in range(3)))
    integ_check = {}
    for integ in ['if_ab3', 'wray_rk3']:
        for dt_v in [0.006, 0.003]:
            u_t, E_t, eps_t = advance_from_snap(dt_v, integ)
            err_u = math.sqrt(sum(float(np.sum(np.abs(u_t[c] - u_ref[c]) ** 2)) for c in range(3))) / norm_ref
            integ_check[f'{integ}_dt{dt_v}'] = {
                'rel_L2_err_u_1tau_eta': err_u,
                'rel_err_E': abs(E_t - E_ref) / E_ref,
                'rel_err_eps': abs(eps_t - eps_ref) / eps_ref,
            }

    # 2) Full Re32_N64 DNS + ETD2 particle run at halved dt=0.003 (save_every=4 -> dt_save=0.012)
    cfg_dt2 = {
        'name': 'Re32_N64_dt003',
        'N': 64, 'nu': 0.03, 'eps_inj': 0.5,
        'integrator_fluid': 'if_ab3',
        'dt': 0.003, 'save_every': 4,
        'T_spinup': 10.8, 'T_prod': 18.0,
        'particle_warmup_tau_eta': 3.0,
        'Np': 1024,
        'St_list': [0.0, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3],
        'seed_fluid': 1032, 'seed_particles': 2032,
    }
    run_out = os.path.join(args.work_dir, 'Re32_N64_dt003')
    meta_dt2 = run_simulation(cfg_dt2, run_out, threads=args.threads, verbose=True)
    res_dt2 = analyze_run('Re32_N64_dt003', base_dir=args.work_dir, do_conv_checks=False)

    r0 = json.load(open(args.dns_json))['Re32_N64']
    comp = {
        'turbulent_1tau_eta_integrator_check': integ_check,
        'Re32_N64_dt006_vs_dt003': {
            'Re_lambda': [r0['meta_summary']['Re_lambda'], res_dt2['meta_summary']['Re_lambda']],
            'cfl_max_dt003': meta_dt2['cfl_max'],
            'lam_hat_dt006': r0['fluid']['lam_hat'],
            'lam_hat_dt003': res_dt2['fluid']['lam_hat'],
            'E_phi_hat_dt006': [r0['fluid']['E_phi_hat_raw'], r0['fluid']['E_phi_hat_se']],
            'E_phi_hat_dt003': [res_dt2['fluid']['E_phi_hat_raw'], res_dt2['fluid']['E_phi_hat_se']],
            'alpha_by_St': {},
        },
    }
    for sk in ['St=0.05', 'St=0.1', 'St=0.2', 'St=0.3']:
        a0, se0 = r0['inertial'][sk]['alpha_full'], r0['inertial'][sk]['alpha_se_combined']
        a1, se1 = res_dt2['inertial'][sk]['alpha_full'], res_dt2['inertial'][sk]['alpha_se_combined']
        z = (a1 - a0) / math.sqrt(se0 ** 2 + se1 ** 2)
        comp['Re32_N64_dt006_vs_dt003']['alpha_by_St'][sk] = {
            'dt006': [round(a0, 4), round(se0, 4)],
            'dt003': [round(a1, 4), round(se1, 4)],
            'rel_diff_pct': round(100.0 * (a1 - a0) / a0, 2),
            'z_diff': round(z, 2),
        }

    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    with open(args.out, 'w') as f:
        json.dump(comp, f, indent=2)
    print(f'Saved {args.out}')


if __name__ == '__main__':
    main()
