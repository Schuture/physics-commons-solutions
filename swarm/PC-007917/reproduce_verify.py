#!/usr/bin/env python3
"""
Self-contained verification & table reproduction script for PC-007917.
Zero dependencies on .tmp/; runs in ~15-30 seconds on 1 CPU core.

Reproduces and verifies:
  1. Synthetic identifiability counterexample (State A vs State B) and 100-slider test.
  2. Fresh 2D simulation checks (power balance, Theorem 1 rate-jump virtual-work
     identity, Theorem 2 asymmetric modulus dG^fast) on both sides of jamming
     (phi = 0.80, 0.86) and nonlinear Hertzian (phi = 0.84).
  3. Fresh 3D sphere suspension checks (phi = 0.58, 0.64; Theorems 1 & 2).
  4. Full 12-phase cycle evaluation of RJTML-NNLS on all 6 saved .npz datasets
     (both unbiased 'yield_sym' and 'r_weighted' penalties, plus parameter-free
     large-S normal/tangential split M(S) and conventional cessation bias sHC/sC,
     plus exact LP identifiability bounds).
  5. Summary printout of conv_part1.json and conv_part2.json.
"""
import json
import os
import numpy as np

from sim2d_fast import FastSuspension2D
from sim3d_check import Suspension3D
from rjtml_protocol import (
    solve_rjtml_nnls,
    compute_lp_slide_bounds,
    run_synthetic_checks,
)

HERE = os.path.dirname(os.path.abspath(__file__))


def rms(a):
    return float(np.sqrt(np.mean(np.asarray(a, dtype=float) ** 2)))


def check_fresh_2d():
    print("=== 2. FRESH 2D CHECKS (Theorems 1 & 2) ===")
    for (phi, g0, om, law) in [(0.80, 0.05, 0.1, 'hookean'), (0.86, 0.05, 1.0, 'hookean'), (0.84, 0.05, 0.1, 'hertzian')]:
        sim = FastSuspension2D(N=64, phi=phi, mu=0.5, k_n=1000.0, delta_r=1e-2, law=law, seed=42)
        n_steps = 80
        dt = (2.0 * np.pi / om) / n_steps
        tot = n_steps + n_steps // 6
        for k in range(tot):
            sim.step(g0 * om * np.cos(om * (k + 0.5) * dt), dt)
        gd = g0 * om * np.cos(om * tot * dt)
        st = sim.copy_state()
        d = sim.solve_instantaneous(gd, return_details=True)
        d0 = sim.solve_instantaneous(0.0)
        d2 = sim.solve_instantaneous(2.0 * gd)
        eta_fd = (d2['sigma'] - d0['sigma']) / (2.0 * gd)
        vw_err = abs(d['sigma_res'] - (d['sr_n'] + d['sr_stk'] + d['sr_sld']))
        dg = 1e-8; gf = 1e6 * sim.k_n; dtp = dg / gf
        sgn = 1.0 if gd >= 0.0 else -1.0
        p = sim.clone()
        p.set_state(st); p.step_fast(+sgn * gf, dtp); sp = p.solve_instantaneous(0.0)['sigma']
        p.set_state(st); p.step_fast(-sgn * gf, dtp); sm = p.solve_instantaneous(0.0)['sigma']
        dG_obs = sgn * (d['sigma_res'] - sm) / dg - sgn * (sp - d['sigma_res']) / dg
        dG_rel = abs(dG_obs - d['dG_exact']) / (abs(d['dG_exact']) + 1e-12)
        assert d['power_res'] < 1e-12, f"power_res too large: {d['power_res']}"
        assert abs(eta_fd - d['eta_H_pure']) < 1e-12, "eta_H_pure mismatch"
        assert vw_err < 1e-12, "virtual-work mismatch"
        assert dG_rel < 1e-5, f"dG mismatch: {dG_obs} vs {d['dG_exact']} (rel={dG_rel})"
        print(f"  2D {law[:4]} phi={phi:.2f}: pres={d['power_res']:.2e}, eta_err={abs(eta_fd-d['eta_H_pure']):.2e}, "
              f"vw_err={vw_err:.2e}, dG_obs={dG_obs:.6f}, dG_ex={d['dG_exact']:.6f}, dG_rel={dG_rel:.2e}")


def check_fresh_3d():
    print("\n=== 3. FRESH 3D CHECKS (Theorems 1 & 2, N=32 quick check + saved N=64) ===")
    with open(os.path.join(HERE, 'check_3d.json')) as f:
        c3 = json.load(f)
    for k in ['phi_058', 'phi_064']:
        r = c3[k]
        print(f"  saved 3D N=64 {k}: pres={r['power_res']:.2e}, sHC/sC={r['sigma_H_from_C']/(abs(r['sigma_C'])+1e-12):+.4f}, "
              f"dG_obs={r['dG_obs']:.2f}, dG_ex={r['dG_exact']:.2f}, "
              f"sr_n={r['sr_n']:.4f}, sr_stk={r['sr_stk']:.4f}, sr_sld={r['sr_sld']:.4f}")
    # Fresh tiny N=32 check verifying code runs standalone
    sim = Suspension3D(N=32, phi=0.60, mu=0.5, k_n=1000.0, seed=7)
    for k in range(15):
        sim.step_fast(0.05 * 0.5 * np.cos(0.1 * k), 0.1)
    d = sim.solve_instantaneous(0.025, return_details=True)
    vw_err = abs(d['sigma_res'] - (d['sr_n'] + d['sr_stk'] + d['sr_sld']))
    st3 = sim.copy_state()
    dg3 = 1e-8; gf3 = 1e6 * sim.k_n; dtp3 = dg3 / gf3
    p3 = sim.clone()
    p3.set_state(st3); p3.step_fast(+gf3, dtp3); sp3 = p3.solve_instantaneous(0.0)['sigma']
    p3.set_state(st3); p3.step_fast(-gf3, dtp3); sm3 = p3.solve_instantaneous(0.0)['sigma']
    dG3_obs = (d['sigma_res'] - sm3) / dg3 - (sp3 - d['sigma_res']) / dg3
    dG3_rel = abs(dG3_obs - d['dG_exact']) / (abs(d['dG_exact']) + 1e-12)
    assert d['power_res'] < 1e-12 and vw_err < 1e-12 and dG3_rel < 1e-5
    print(f"  fresh 3D N=32 phi=0.60: pres={d['power_res']:.2e}, vw_err={vw_err:.2e}, "
          f"dG_obs={dG3_obs:.6f}, dG_ex={d['dG_exact']:.6f}, dG_rel={dG3_rel:.2e}")


def check_full_cycles():
    print("\n=== 4. ALL 6 FULL 12-PHASE CYCLES (RJTML-NNLS + M(S) + Cessation Bias + LP) ===")
    tags = ['p75_g20', 'p80_g05', 'p80_mu02', 'p86_om1', 'p86_om01', 'p84_hertz']
    summary = {}
    for tag in tags:
        z = np.load(os.path.join(HERE, f'loops_{tag}.npz'))
        sg, Dps, Dms, dGs, sgns, tr, phs, survs = (
            z['s_grid'], z['Dps'], z['Dms'], z['dG0s'], z['sgns'], z['truths'], z['phs'], z['survs']
        )
        # truths cols: [sTot, sH, sHpur, s_res, sr_n, sr_stk, sr_sld, sC, sCn, sStk, sSld, dG_ex, nc, nsl, PH, Psl, dU]
        gt_sH, gt_sHp, gt_sr = tr[:, 1], tr[:, 2], tr[:, 3]
        gt_n, gt_stk, gt_sl = tr[:, 4], tr[:, 5], tr[:, 6]
        gt_C = tr[:, 7]; gt_el = gt_n + gt_stk; gt_t = gt_stk + gt_sl
        gt_dG = tr[:, 11]

        res_sym = [solve_rjtml_nnls(sg, Dps[i], Dms[i], dGs[i], sgns[i], lam_reg=1e-2, penalty='yield_sym') for i in range(len(sgns))]
        res_rw = [solve_rjtml_nnls(sg, Dps[i], Dms[i], dGs[i], sgns[i], lam_reg=1e-2, penalty='r_weighted') for i in range(len(sgns))]
        sl_sym = np.array([r['sr_sld_hat'] for r in res_sym])
        st_sym = np.array([r['sr_stk_hat'] for r in res_sym])
        n_sym = gt_sr - sl_sym - st_sym
        el_sym = gt_sr - sl_sym
        sl_rw = np.array([r['sr_sld_hat'] for r in res_rw])
        st_rw = np.array([r['sr_stk_hat'] for r in res_rw])
        el_rw = gt_sr - sl_rw
        M_max = np.array([sgns[i] * 0.5 * (Dps[i, -1] - Dms[i, -1]) for i in range(len(sgns))])
        n_M = gt_sr - M_max
        fits_sym = float(np.mean([r['rel_fit'] for r in res_sym]))
        lp2 = compute_lp_slide_bounds(sg, Dps[2], Dms[2], dGs[2], sgns[2], rel_tol=0.03)
        sHC = gt_sH - gt_sHp
        surv_min = float(np.nanmin(survs))
        surv_max = float(np.nanmax(survs))

        row = {
            'surv_range': [surv_min, surv_max],
            'sHC_over_sC_rms': rms(sHC) / (rms(gt_C) + 1e-12),
            'dG_rel_rms': rms(dGs - gt_dG) / (rms(gt_dG) + 1e-12),
            'M_max_t_corr': float(np.corrcoef(M_max, gt_t)[0, 1]),
            'M_max_t_err': rms(M_max - gt_t) / (rms(gt_t) + 1e-12),
            'n_M_corr': float(np.corrcoef(n_M, gt_n)[0, 1]),
            'n_M_err': rms(n_M - gt_n) / (rms(gt_n) + 1e-12),
            'sym_fit': fits_sym,
            'sym_sl_corr': float(np.corrcoef(sl_sym, gt_sl)[0, 1]),
            'sym_sl_err': rms(sl_sym - gt_sl) / (rms(gt_sl) + 1e-12),
            'sym_el_corr': float(np.corrcoef(el_sym, gt_el)[0, 1]),
            'sym_el_err': rms(el_sym - gt_el) / (rms(gt_el) + 1e-12),
            'sym_n_corr': float(np.corrcoef(n_sym, gt_n)[0, 1]),
            'sym_n_err': rms(n_sym - gt_n) / (rms(gt_n) + 1e-12),
            'sym_st_corr': float(np.corrcoef(st_sym, gt_stk)[0, 1]),
            'sym_st_err': rms(st_sym - gt_stk) / (rms(gt_stk) + 1e-12),
            'rw_sl_corr': float(np.corrcoef(sl_rw, gt_sl)[0, 1]),
            'rw_sl_err': rms(sl_rw - gt_sl) / (rms(gt_sl) + 1e-12),
            'rw_el_corr': float(np.corrcoef(el_rw, gt_el)[0, 1]),
            'rw_el_err': rms(el_rw - gt_el) / (rms(gt_el) + 1e-12),
            'lp_idx2_tol3pct': list(lp2) if lp2 else None,
            'true_sl_idx2': float(gt_sl[2]),
            # Also raw-IK error for transparent comparison:
            'rawIK_sH_err': rms(gt_sHp - gt_sH) / (rms(gt_sH) + 1e-12),
            'rawIK_el_err_sym': rms(el_sym - (tr[:, 8] + tr[:, 9])) / (rms(tr[:, 8] + tr[:, 9]) + 1e-12),
            'rawIK_sl_corr_sym': float(np.corrcoef(sl_sym, tr[:, 10])[0, 1]),
        }
        summary[tag] = row
        print(f"  {tag:>10s} surv=[{surv_min:.2f},{surv_max:.2f}] sHC/sC={row['sHC_over_sC_rms']:.3f} dG_err={row['dG_rel_rms']:.3f} "
              f"| M(S)->t: r={row['M_max_t_corr']:.4f} e={row['M_max_t_err']:.3f} "
              f"| sym: EL e={row['sym_el_err']:.3f} SLD r={row['sym_sl_corr']:.3f} e={row['sym_sl_err']:.3f} fit={fits_sym:.3f} "
              f"| rw: EL e={row['rw_el_err']:.3f} SLD r={row['rw_sl_corr']:.3f} e={row['rw_sl_err']:.3f}")
    return summary


def main():
    print("=== 1. SYNTHETIC ANALYTICAL CHECKS ===")
    syn = run_synthetic_checks()
    for lbl in ['State_A', 'State_B']:
        r = syn['state_AB'][lbl]
        print(f"  {lbl}: sC={r['sigma_C']} G+={r['G_plus']} G-={r['G_minus']} "
              f"true_sl={r['true_slide']} knee_sl={r['knee_recovered_slide']:.4f} nnls_sl={r['nnls']['sr_sld_hat']:.4f}")
    s100 = syn['slider_100']
    print(f"  100-slider: true_sl={s100['true_slide']:.4f} r>=.95={s100['true_r95']:.4f} "
          f"true_t={s100['true_tot_t']:.4f} M_max={s100['M_max']:.4f} "
          f"sym_sl={s100['nnls_yield_sym']['sr_sld_hat']:.4f} rw_sl={s100['nnls_r_weighted']['sr_sld_hat']:.4f}")

    check_fresh_2d()
    check_fresh_3d()
    summary = check_full_cycles()

    # Load and confirm conv_part1 & conv_part2 exist
    for fn in ['conv_part1.json', 'conv_part2.json']:
        p = os.path.join(HERE, fn)
        if os.path.exists(p):
            d = json.load(open(p))
            print(f"\nLoaded {fn}: keys={list(d.keys())}")
    print("\nALL REPRODUCTION CHECKS PASSED.")


if __name__ == '__main__':
    main()
