#!/usr/bin/env python3
"""
Self-contained verification & table reproduction script for PC-007917.
No external temporary dependencies; runs in ~45 seconds on 1 CPU core.

Reproduces and verifies:
  1. Synthetic analytical checks:
     - Two-slider instantaneous non-identifiability counterexample (State A vs State B)
     - 100-slider continuous distribution test
     - 2-particle 1-contact raw-IK non-identifiability certificate (Theorem 3b)
     - 3-contact static-equilibrium VW-vs-IK projection counterexample
  2. Fresh 2D simulation checks (power balance, Theorem 1 rate-jump virtual-work
     identity, Theorem 2 asymmetric modulus dG^fast, and midpoint loop reversibility)
     on both sides of jamming (phi = 0.80, 0.86) and nonlinear Hertzian (phi = 0.84).
  3. Fresh 3D sphere suspension checks (saved N=64 check_3d.json + fresh N=32 check).
  4. Full 12-phase cycle evaluation on all 6 converged midpoint loops_*.npz datasets
     against BOTH virtual-work targets AND raw Irving-Kirkwood contact forces,
     explicitly compared against the zero-sliding baseline (sigma_res, 0) and
     exact virtual-work / exact-IK-sliding oracles, plus parameter-free M(S),
     cessation bias sHC/sC, and exact LP identifiability bounds.
  5. Summary printout of conv_part1.json, conv_part2.json, and conv_loops_substep.json.
"""
import json
import os
import numpy as np

from scipy.sparse.linalg import spsolve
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
    print("\n=== 2. FRESH 2D CHECKS (Theorems 1 & 2 + Midpoint Loop Reversibility) ===")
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
        d0 = sim.solve_instantaneous(0.0, return_details=True)
        d2 = sim.solve_instantaneous(2.0 * gd)
        eta_fd = (d2['sigma'] - d0['sigma']) / (2.0 * gd)
        vw_err = abs(d['sigma_res'] - (d['sr_n'] + d['sr_stk'] + d['sr_sld']))
        pyth_err = abs(d['P_H'] - (d['eta_H_pure'] * gd * gd + d0['P_H']))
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
        assert pyth_err < 1e-12, f"Pythagorean dissipation mismatch: {pyth_err}"
        assert dG_rel < 1e-5, f"dG mismatch: {dG_obs} vs {d['dG_exact']} (rel={dG_rel})"

        # Quick midpoint loop reversibility check on L_-(0.05) at ds_sub=1.5e-3
        q = sim.clone(); q.set_state(st)
        s_chk = 0.05; gp_chk = 1e4 * sim.k_n
        n_chk = int(np.ceil(s_chk / 1.5e-3)); dtt = (s_chk / n_chk) / gp_chk
        for _ in range(n_chk): q.step_fast_midpoint(-sgn * gp_chk, dtt)
        for _ in range(n_chk): q.step_fast_midpoint(+sgn * gp_chk, dtt)
        de = q.solve_instantaneous(0.0, return_details=True)
        dx = q.x - st['x']; dx -= np.rint(dx / sim.L) * sim.L
        dy = q.y - st['y']; dy -= np.rint(dy / sim.L) * sim.L
        ret_disp = float(np.max(np.hypot(dx, dy)))
        d_sr_n = abs(de['sr_n'] - d0['sr_n'])
        assert ret_disp < 1e-4 and d_sr_n < 1e-3, f"midpoint loop reversibility check failed: {ret_disp}, {d_sr_n}"

        # Microscopic yield-strain separation between sliding vs interior contacts
        ii, jj, _, _, _, delta, nx, ny, tx, ty, li, lj, en, et, _, _ = sim._pair_geom_and_lub()
        act = delta > 0.0
        fna, kna, kta = sim._normal_force_and_stiff(delta[act])
        ia, ja = ii[act], jj[act]
        xia = sim._get_xi_arr(ia, ja, delta[act])
        fta = np.clip(kta * xia, -sim.mu * fna, sim.mu * fna)
        ur = d['u_rate']; vtr = (ur[3*ja]-ur[3*ia])*tx[act] + (ur[3*ja+1]-ur[3*ia+1])*ty[act] - (li[act]*ur[3*ia+2]+lj[act]*ur[3*ja+2]) + et[act]
        ui = d['u']; vni = (ui[3*ja]-ui[3*ia])*nx[act] + (ui[3*ja+1]-ui[3*ia+1])*ny[act] + en[act]*gd
        vti = (ui[3*ja]-ui[3*ia])*tx[act] + (ui[3*ja+1]-ui[3*ia+1])*ty[act] - (li[act]*ui[3*ia+2]+lj[act]*ui[3*ja+2]) + et[act]*gd
        inv_a = (2.0 / 3.0) if sim.law == 'hertzian' else 1.0
        at_c = np.abs(fta) >= sim.mu * fna * (1.0 - 1e-10)
        sl_m = at_c & (fta * (vti - inv_a * np.where(fta >= 0, 1.0, -1.0) * sim.mu * kna * (-vni) / kta) > 0.0)
        w_c = kta * (vtr ** 2) / sim.A
        sy_c = (sim.mu * fna) / (kta * np.abs(vtr) + 1e-15)
        sy_sl = float(np.sum(w_c[sl_m] * sy_c[sl_m]) / (np.sum(w_c[sl_m]) + 1e-15)) if np.any(sl_m) else 0.0
        sy_st = float(np.sum(w_c[~at_c] * sy_c[~at_c]) / (np.sum(w_c[~at_c]) + 1e-15)) if np.any(~at_c) else 0.0
        print(f"  2D {law[:4]} phi={phi:.2f}: pres={d['power_res']:.2e}, eta_err={abs(eta_fd-d['eta_H_pure']):.2e}, "
              f"vw_err={vw_err:.2e}, pyth_err={pyth_err:.2e}, dG_rel={dG_rel:.2e}, "
              f"mid_ret={ret_disp:.2e}, |d_sr_n|={d_sr_n:.2e}, sy_int/sy_sl={sy_st/(sy_sl+1e-15):.2f}x")

        # C^1-smooth continuous non-cloning burst check (gp_hat=0.10, no rate jump or state cloning)
        dg_p = 1e-7; gd_peak = 0.10 * sim.k_n; T_b = 2.0 * np.pi * dg_p / gd_peak; n_c = 64; dt_p = T_b / n_c
        qb = sim.clone(); qb.set_state(st)
        sig0_b = qb.solve_instantaneous(gd)['sigma']
        sigs_b = {}
        dg_peak_eff = 0.0
        for j in range(n_c):
            tau_m = (j + 0.5) * dt_p
            s_half = 1.0 if tau_m < 0.5 * T_b else -1.0
            gd_p_m = s_half * gd_peak * np.sin(4.0 * np.pi * tau_m / T_b)
            if j < n_c // 4:
                dg_peak_eff += gd_p_m * dt_p
            qb.step_fast_midpoint(gd + gd_p_m, dt_p)
            if j + 1 in (n_c // 8, 3 * n_c // 8, n_c):
                tau_e = (j + 1) * dt_p
                gd_e = gd + (0.0 if j + 1 == n_c else gd_peak * np.sin(4.0 * np.pi * tau_e / T_b))
                sigs_b[j + 1] = qb.solve_instantaneous(gd_e)['sigma']
        eta_b = (sigs_b[n_c // 8] - sigs_b[3 * n_c // 8]) / (2.0 * gd_peak)
        sres_b = sig0_b - eta_b * gd
        dG_b = (sig0_b - sigs_b[n_c]) / dg_peak_eff
        eta_b_err = abs(eta_b - d['eta_H_pure']) / d['eta_H_pure']
        sres_b_err = abs(sres_b - d['sigma_res']) / abs(d['sigma_res'])
        dG_b_err = abs(dG_b - d['dG_exact']) / (abs(d['dG_exact']) + 1e-12)
        assert eta_b_err < 1e-5 and sres_b_err < 1e-5 and dG_b_err < 1e-2
        print(f"    C1-burst (gp_hat=0.10): eta_err={eta_b_err:.2e}, sres_err={sres_b_err:.2e}, dG_rel={dG_b_err:.2e}")


def check_fresh_3d():
    print("\n=== 3. FRESH 3D CHECKS (Theorems 1 & 2, saved N=64 + fresh N=32) ===")
    with open(os.path.join(HERE, 'check_3d.json')) as f:
        c3 = json.load(f)
    for k in ['phi_058', 'phi_064']:
        r = c3[k]
        dG_rel = abs(r['dG_obs'] - r['dG_exact']) / (abs(r['dG_exact']) + 1e-12)
        sr_t = r['sr_stk'] + r['sr_sld']
        assert r['pyth_err'] < 1e-12 and r['max_ret_disp_Lm'] < 5e-5 and abs(r['spurious_d_sr_n_Lm']) < 2e-4
        print(f"  saved 3D N=64 {k}: pres={r['power_res']:.2e}, pyth={r['pyth_err']:.2e}, sHC/sC={r['sigma_H_from_C']/(abs(r['sigma_C'])+1e-12):+.4f}, "
              f"dG_rel={dG_rel:.2e}, M/sr_t={r['M_max']/sr_t:.3f} (|dx|={r['max_ret_disp_Lm']:.2e}), "
              f"sr_sld/sC_sld={r['sr_sld']/(r['sigma_C_t_slide']+1e-12):.2f}x")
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
    print("\n=== 4. ALL 6 CONVERGED 12-PHASE CYCLES (VW & Raw IK vs Zero-Sliding Baseline) ===")
    tags = ['p75_g20', 'p80_g05', 'p80_mu02', 'p86_om1', 'p86_om01', 'p84_hertz']
    summary = {}
    mean_keys = [
        'vw_sl_sym', 'vw_sl_rw', 'vw_sl_zero',
        'vw_el_sym', 'vw_el_rw', 'vw_el_zero',
        'ik_sl_sym', 'ik_sl_rw', 'ik_sl_zero',
        'ik_el_sym', 'ik_el_rw', 'ik_el_zero',
        'oracle_vw_vs_ik_sl', 'oracle_vw_vs_ik_el', 'oracle_ik_sl_on_sres_el',
        'M_max_t_err', 'dG_rel_rms', 'sym_fit',
    ]
    acc = {k: [] for k in mean_keys}

    for tag in tags:
        z = np.load(os.path.join(HERE, f'loops_{tag}.npz'))
        sg, Dps, Dms, dGs, sgns, tr, phs, survs = (
            z['s_grid'], z['Dps'], z['Dms'], z['dG0s'], z['sgns'], z['truths'], z['phs'], z['survs']
        )
        meta = json.loads(str(z['meta_json'])) if 'meta_json' in z else {}
        # truths cols: [sTot, sH, sHpur, s_res, sr_n, sr_stk, sr_sld, sC, sCn, sStk, sSld, dG_ex, nc, nsl, PH, Psl, dU]
        gt_sH, gt_sHp, gt_sr = tr[:, 1], tr[:, 2], tr[:, 3]
        gt_n, gt_stk, gt_sl = tr[:, 4], tr[:, 5], tr[:, 6]
        gt_C, gt_Cn, gt_Cstk, gt_Csld = tr[:, 7], tr[:, 8], tr[:, 9], tr[:, 10]
        gt_el = gt_n + gt_stk
        gt_t = gt_stk + gt_sl
        gt_Cel = gt_Cn + gt_Cstk
        gt_dG = tr[:, 11]
        sHC = gt_sH - gt_sHp

        res_sym = [solve_rjtml_nnls(sg, Dps[i], Dms[i], dGs[i], sgns[i], lam_reg=1e-2, penalty='yield_sym') for i in range(len(sgns))]
        res_rw = [solve_rjtml_nnls(sg, Dps[i], Dms[i], dGs[i], sgns[i], lam_reg=1e-2, penalty='r_weighted') for i in range(len(sgns))]
        sl_sym = np.array([r['sr_sld_hat'] for r in res_sym])
        st_sym = np.array([r['sr_stk_hat'] for r in res_sym])
        n_sym = gt_sr - sl_sym - st_sym
        el_sym = gt_sr - sl_sym
        sl_rw = np.array([r['sr_sld_hat'] for r in res_rw])
        el_rw = gt_sr - sl_rw
        M_max = np.array([sgns[i] * 0.5 * (Dps[i, -1] - Dms[i, -1]) for i in range(len(sgns))])
        n_M = gt_sr - M_max
        fits_sym = float(np.mean([r['rel_fit'] for r in res_sym]))
        lp2_f1 = compute_lp_slide_bounds(sg, Dps[2], Dms[2], dGs[2], sgns[2], rel_tol=0.005, sy_max_fac=1.0)
        lp2_f4 = compute_lp_slide_bounds(sg, Dps[2], Dms[2], dGs[2], sgns[2], rel_tol=0.005, sy_max_fac=4.0)
        surv_min = float(np.nanmin(survs))
        surv_max = float(np.nanmax(survs))

        row = {
            'integrator': meta.get('integrator', 'unknown'),
            'ds_sub': meta.get('ds_sub', None),
            'surv_range': [surv_min, surv_max],
            'sHC_over_sC_rms': rms(sHC) / (rms(gt_C) + 1e-12),
            'sHp_vs_sH_rms': rms(gt_sHp - gt_sH) / (rms(gt_sH) + 1e-12),
            'dG_rel_rms': rms(dGs - gt_dG) / (rms(gt_dG) + 1e-12),
            'dG_corr': float(np.corrcoef(dGs, gt_dG)[0, 1]),
            'M_max_t_corr': float(np.corrcoef(M_max, gt_t)[0, 1]),
            'M_max_t_err': rms(M_max - gt_t) / (rms(gt_t) + 1e-12),
            'n_M_corr': float(np.corrcoef(n_M, gt_n)[0, 1]),
            'n_M_err': rms(n_M - gt_n) / (rms(gt_n) + 1e-12),
            'sym_fit': fits_sym,
            # Virtual-work targets vs zero-sliding baseline (s_res, 0)
            'vw_sl_sym': rms(sl_sym - gt_sl) / (rms(gt_sl) + 1e-12),
            'vw_sl_rw': rms(sl_rw - gt_sl) / (rms(gt_sl) + 1e-12),
            'vw_sl_zero': 1.0,
            'vw_el_sym': rms(el_sym - gt_el) / (rms(gt_el) + 1e-12),
            'vw_el_rw': rms(el_rw - gt_el) / (rms(gt_el) + 1e-12),
            'vw_el_zero': rms(gt_sr - gt_el) / (rms(gt_el) + 1e-12),
            # Raw Irving-Kirkwood contact-force targets vs zero-sliding baseline (s_res, 0)
            'ik_sl_sym': rms(sl_sym - gt_Csld) / (rms(gt_Csld) + 1e-12),
            'ik_sl_rw': rms(sl_rw - gt_Csld) / (rms(gt_Csld) + 1e-12),
            'ik_sl_zero': 1.0,
            'ik_el_sym': rms(el_sym - gt_Cel) / (rms(gt_Cel) + 1e-12),
            'ik_el_rw': rms(el_rw - gt_Cel) / (rms(gt_Cel) + 1e-12),
            'ik_el_zero': rms(gt_sr - gt_Cel) / (rms(gt_Cel) + 1e-12),
            # Oracle diagnostics against raw IK
            'oracle_vw_vs_ik_sl': rms(gt_sl - gt_Csld) / (rms(gt_Csld) + 1e-12),
            'oracle_vw_vs_ik_el': rms(gt_el - gt_Cel) / (rms(gt_Cel) + 1e-12),
            'oracle_ik_sl_on_sres_el': rms((gt_sr - gt_Csld) - gt_Cel) / (rms(gt_Cel) + 1e-12),
            'vw_sl_corr_sym': float(np.corrcoef(sl_sym, gt_sl)[0, 1]),
            'vw_el_corr_sym': float(np.corrcoef(el_sym, gt_el)[0, 1]),
            'sym_n_err': rms(n_sym - gt_n) / (rms(gt_n) + 1e-12),
            'sym_st_err': rms(st_sym - gt_stk) / (rms(gt_stk) + 1e-12),
            'lp_idx2_tol05pct_f1': list(lp2_f1) if lp2_f1 else None,
            'lp_idx2_tol05pct_f4': list(lp2_f4) if lp2_f4 else None,
        }
        for k in mean_keys:
            acc[k].append(row[k])
        summary[tag] = row
        print(
            f"  {tag:>9s} [{row['integrator']}, ds={row['ds_sub']}] surv=[{surv_min:.2f},{surv_max:.2f}] "
            f"sHC/sC={row['sHC_over_sC_rms']:.3f} dG_e={row['dG_rel_rms']:.4f} M_e={row['M_max_t_err']:.3f} (r={row['M_max_t_corr']:.4f}) fit={fits_sym:.4f}\n"
            f"            VW  sl(sym/rw/0)={row['vw_sl_sym']:.3f}/{row['vw_sl_rw']:.3f}/1.000  el(sym/rw/0)={row['vw_el_sym']:.3f}/{row['vw_el_rw']:.3f}/{row['vw_el_zero']:.3f}\n"
            f"            IK  sl(sym/rw/0)={row['ik_sl_sym']:.3f}/{row['ik_sl_rw']:.3f}/1.000  el(sym/rw/0)={row['ik_el_sym']:.3f}/{row['ik_el_rw']:.3f}/{row['ik_el_zero']:.3f}  "
            f"| oracleVW(sl/el)={row['oracle_vw_vs_ik_sl']:.3f}/{row['oracle_vw_vs_ik_el']:.3f}  sres-sCsld={row['oracle_ik_sl_on_sres_el']:.3f}"
        )

    print(
        f"  6-CYCLE MEANS:\n"
        f"    dG_err={np.mean(acc['dG_rel_rms']):.4f}, M(S)_err={np.mean(acc['M_max_t_err']):.3f}, sym_fit={np.mean(acc['sym_fit']):.4f}\n"
        f"    VW  sl(sym/rw/0)={np.mean(acc['vw_sl_sym']):.3f}/{np.mean(acc['vw_sl_rw']):.3f}/1.000  "
        f"el(sym/rw/0)={np.mean(acc['vw_el_sym']):.3f}/{np.mean(acc['vw_el_rw']):.3f}/{np.mean(acc['vw_el_zero']):.3f}\n"
        f"    IK  sl(sym/rw/0)={np.mean(acc['ik_sl_sym']):.3f}/{np.mean(acc['ik_sl_rw']):.3f}/1.000  "
        f"el(sym/rw/0)={np.mean(acc['ik_el_sym']):.3f}/{np.mean(acc['ik_el_rw']):.3f}/{np.mean(acc['ik_el_zero']):.3f}\n"
        f"    Oracles vs IK: exactVW(sl/el)={np.mean(acc['oracle_vw_vs_ik_sl']):.3f}/{np.mean(acc['oracle_vw_vs_ik_el']):.3f}, "
        f"exact_sres-sCsld_el={np.mean(acc['oracle_ik_sl_on_sres_el']):.3f}"
    )
    return summary


def check_delta_r_vw_ik():
    print("\n=== 5. LUBRICATION ROUGHNESS SCALING OF VW/IK AMPLIFICATION (N=64) ===")
    for phi, om in [(0.80, 0.1), (0.86, 1.0)]:
        for dr in [1e-1, 1e-2, 1e-3]:
            sim = FastSuspension2D(N=64, phi=phi, mu=0.5, k_n=1000.0, delta_r=dr, seed=42)
            g0 = 0.05; n_steps = 80; dt = (2.0 * np.pi / om) / n_steps
            for k in range(n_steps + n_steps // 6):
                sim.step(g0 * om * np.cos(om * (k + 0.5) * dt), dt)
            gd = g0 * om * np.cos(om * (n_steps + n_steps // 6) * dt)
            d = sim.solve_instantaneous(gd, return_details=True)
            r_n = d['sr_n'] / (d['sigma_C_n'] + 1e-12)
            r_stk = d['sr_stk'] / (d['sigma_C_t_stick'] + 1e-12)
            r_sld = d['sr_sld'] / (d['sigma_C_t_slide'] + 1e-12)
            print(f"  phi={phi:.2f} delta_r={dr:.0e}: sHC/sC={d['sigma_H_from_C']/(d['sigma_C']+1e-12):+.3f} "
                  f"| sr_n/sCn={r_n:.3f}, sr_stk/sCstk={r_stk:.3f}, sr_sld/sCsld={r_sld:.3f}")


def check_substep_convergence_json():
    print("\n=== 6. SUBSTEP CONVERGENCE AUDIT (conv_loops_substep.json) ===")
    p = os.path.join(HERE, 'conv_loops_substep.json')
    d = json.load(open(p))
    for tag, rec in d.items():
        runs = {(r['integrator'], r['ds_sub']): r for r in rec['runs']}
        m15 = runs[('midpoint', 1.5e-3)]
        m075 = runs[('midpoint', 7.5e-4)]
        e30 = runs[('euler', 3.0e-3)]
        rel_M = abs(m15['M_max'] - m075['M_max']) / (abs(m075['M_max']) + 1e-12)
        rel_sym = abs(m15['sl_sym'] - m075['sl_sym']) / (abs(m075['sl_sym']) + 1e-12)
        assert rel_M < 1e-3 and rel_sym < 1e-3, f"midpoint convergence check failed on {tag}: {rel_M}, {rel_sym}"
        assert m15['max_return_disp_Lm'] < 2e-5 and abs(m15['spurious_d_sr_n_Lm']) < 2e-4
        print(f"  {tag:>9s}: mid(1.5e-3 vs 7.5e-4) rel_M={rel_M:.2e}, rel_sym={rel_sym:.2e}, "
              f"|dx|={m15['max_return_disp_Lm']:.2e} (Euler 3e-3: {e30['max_return_disp_Lm']:.2e}), "
              f"d_sr_n={m15['spurious_d_sr_n_Lm']:+.2e} (Euler 3e-3: {e30['spurious_d_sr_n_Lm']:+.2e})")


def check_alternative_protocols_and_dissipation():
    print("\n=== 7. ALTERNATIVE PROTOCOLS, QUADRATURE-INVARIANT NNLS & CYCLE DISSIPATION ===")
    tags = ['p75_g20', 'p80_g05', 'p80_mu02', 'p86_om1', 'p86_om01', 'p84_hertz']
    # 7a. Quadrature-weighted (discretization-invariant) NNLS check
    for rmax, nr in [(0.90, 9), (0.98, 15)]:
        vws, iks = [], []
        for tag in tags:
            z = np.load(os.path.join(HERE, f'loops_{tag}.npz'))
            sg, Dps, Dms, dGs, sgns, tr = z['s_grid'], z['Dps'], z['Dms'], z['dG0s'], z['sgns'], z['truths']
            sl = np.array([
                solve_rjtml_nnls(sg, Dps[i], Dms[i], dGs[i], sgns[i],
                                 r_max=rmax, n_r=nr, n_sy=20, sy_max_fac=1.0,
                                 row_floor_frac=1e-3, quad_weight=True)['sr_sld_hat']
                for i in range(12)
            ])
            vws.append(rms(sl - tr[:, 6]) / rms(tr[:, 6]))
            iks.append(rms(sl - tr[:, 10]) / rms(tr[:, 10]))
        print(f"  quad-weighted NNLS (r_max={rmax:.2f}, n_r={nr:2d}): 6-cycle mean VW_sl={np.mean(vws):.3f}, IK_sl={np.mean(iks):.3f}")

    # 7b. Cycle-integrated Pythagorean dissipation split P_H = P_H^pure + P_H^recoil
    params = {'p75_g20': (0.20, 0.5), 'p80_g05': (0.05, 0.1), 'p80_mu02': (0.20, 0.1),
              'p86_om1': (0.05, 1.0), 'p86_om01': (0.05, 0.1), 'p84_hertz': (0.05, 0.1)}
    for tag in ['p80_g05', 'p86_om01', 'p84_hertz']:
        z = np.load(os.path.join(HERE, f'loops_{tag}.npz'))
        tr, phs = z['truths'], z['phs']
        g0, om = params[tag]
        dt_ph = (2.0 * np.pi / om) / 12.0
        gdot = np.array([0.0 if m in (3, 9) else g0 * om * np.cos(phs[m] * np.pi) for m in range(12)])
        W_Hpur = float(np.sum(tr[:, 2] * gdot) * dt_ph)
        W_Hrec = float(np.sum(tr[:, 14] - tr[:, 2] * gdot) * dt_ph)
        W_Psl = float(np.sum(tr[:, 15]) * dt_ph)
        W_sCsld = float(np.sum(tr[:, 10] * gdot) * dt_ph)
        assert float(np.min(tr[:, 14] - tr[:, 2] * gdot)) >= -1e-12
        print(f"  cycle dissipation {tag:>9s}: W_Hrec/W_H={W_Hrec/(W_Hpur+W_Hrec):.2f}, W_sCsld/W_Psl={W_sCsld/W_Psl:.2f} (W_Psl={W_Psl:.4f}, W_sCsld={W_sCsld:.4f})")

    # 7c. Zero-stress recovery (sigma=0) & quasi-static elastic-mode VW (N=64)
    for tag, phi, om in [('p80_g05', 0.80, 0.1), ('p86_om1', 0.86, 1.0), ('p86_om01', 0.86, 0.1)]:
        sim = FastSuspension2D(N=64, phi=phi, mu=0.5, k_n=1000.0, delta_r=1e-2, seed=42)
        g0 = 0.05; n_steps = 80; dt = (2.0 * np.pi / om) / n_steps
        for k in range(n_steps + n_steps // 6):
            sim.step(g0 * om * np.cos(om * (k + 0.5) * dt), dt)
        gd = g0 * om * np.cos(om * (n_steps + n_steps // 6) * dt)
        st = sim.copy_state()
        d = sim.solve_instantaneous(gd, return_details=True)
        dg = 1e-8; gf = 1e6 * sim.k_n
        p = sim.clone(); p.set_state(st); p.step_fast(-gf, dg / gf)
        Gm = (d['sigma_res'] - p.solve_instantaneous(0.0)['sigma']) / dg

        # Zero-stress recovery hold sigma(t') = 0
        q = sim.clone(); q.set_state(st)
        g_rec = 0.0; E_H = 0.0; E_sl = 0.0
        for dtr in [1e-4]*10 + [5e-4]*10 + [2e-3]*15 + [1e-2]*20 + [5e-2]*20 + [0.2]*20:
            dq = q.solve_instantaneous(0.0, return_details=True)
            gd_r = -dq['sigma_res'] / dq['eta_H_pure']
            dq2 = q.solve_instantaneous(gd_r, return_details=False)
            E_H += dq2['P_H'] * dtr; E_sl += dq2['P_slide'] * dtr
            q.step(gd_r, dtr); g_rec += -gd_r * dtr
        s_res_end = q.solve_instantaneous(0.0)['sigma']

        # Elastic-mode virtual work u_el = K^{-1} f_aff
        ii, jj, dx, dy, r, delta, nx, ny, tx, ty, li, lj, en, et, Rn, Rt = sim._pair_geom_and_lub()
        act = delta > 0.0
        ia, ja, nxa, nya, txa, tya, lia, lja, ena, eta, da = (
            ii[act], jj[act], nx[act], ny[act], tx[act], ty[act], li[act], lj[act], en[act], et[act], delta[act]
        )
        fna, kna, kta = sim._normal_force_and_stiff(da)
        xia = sim._get_xi_arr(ia, ja, da)
        fta = np.clip(kta * xia, -sim.mu * fna, sim.mu * fna)
        K_mat = sim._build_sparse(ia, ja, nxa, nya, txa, tya, lia, lja, kna, kta)
        rhs = np.zeros(3 * sim.N)
        rx = -(kna * ena * nxa + kta * eta * txa); ry = -(kna * ena * nya + kta * eta * tya)
        np.add.at(rhs, 3*ia, -rx); np.add.at(rhs, 3*ia+1, -ry); np.add.at(rhs, 3*ia+2, kta * eta * lia)
        np.add.at(rhs, 3*ja,  rx); np.add.at(rhs, 3*ja+1,  ry); np.add.at(rhs, 3*ja+2, kta * eta * lja)
        u_el = spsolve(K_mat, rhs)
        uvx, uvy, uw = u_el[0::3], u_el[1::3], u_el[2::3]
        vt_e = (uvx[ja]-uvx[ia])*txa + (uvy[ja]-uvy[ia])*tya - (lia*uw[ia]+lja*uw[ja]) + eta
        ui = d['u']; ivx, ivy, iw = ui[0::3], ui[1::3], ui[2::3]
        vn_i = (ivx[ja]-ivx[ia])*nxa + (ivy[ja]-ivy[ia])*nya + ena*gd
        vt_i = (ivx[ja]-ivx[ia])*txa + (ivy[ja]-ivy[ia])*tya - (lia*iw[ia]+lja*iw[ja]) + eta*gd
        at_c = np.abs(fta) >= sim.mu * fna * (1.0 - 1e-10)
        sl_m = at_c & (fta * (vt_i - np.where(fta >= 0, 1.0, -1.0) * sim.mu * kna * (-vn_i) / kta) > 0.0)
        evw_sld = float(np.sum(vt_e[sl_m] * fta[sl_m])) / sim.A
        sCel = d['sigma_C_n'] + d['sigma_C_t_stick']
        print(f"  alt-proto {tag:>8s} (N=64): sigma=0 Gm*g_rec={Gm*g_rec:.3f} vs sCel={sCel:.3f} (s_res_end={s_res_end:.4f}, E_H/E_sl={E_H/(E_sl+1e-12):.1f}) "
              f"| elastic-VW sld/sCsld={evw_sld/(d['sigma_C_t_slide']+1e-12):.2f}x")

    # 7d. Stokes-drag-only (include_lub=False) control ablation audit
    ab_p = os.path.join(HERE, 'ablation_nolub.json')
    if os.path.exists(ab_p):
        ab = json.load(open(ab_p))
        for tag, r in ab.items():
            assert r['max_vw_ik_diff'] < 1e-12
            print(f"  nolub-ablation {tag}: max|VW-IK|={r['max_vw_ik_diff']:.2e}, "
                  f"sl(sym/rw/0)={r['sl_sym_err']:.3f}/{r['sl_rw_err']:.3f}/1.000, "
                  f"el(sym/rw/0)={r['el_sym_err']:.3f}/{r['el_rw_err']:.3f}/{r['el_zero_err']:.3f}")


def main():
    print("=== 1. SYNTHETIC ANALYTICAL CHECKS & NON-IDENTIFIABILITY CERTIFICATES ===")
    syn = run_synthetic_checks()
    for lbl in ['State_A', 'State_B']:
        r = syn['state_AB'][lbl]
        print(f"  {lbl}: sC={r['sigma_C']} G+={r['G_plus']} G-={r['G_minus']} "
              f"true_sl={r['true_slide']} knee_sl={r['knee_recovered_slide']:.4f} nnls_sl={r['nnls']['sr_sld_hat']:.4f}")
    s100 = syn['slider_100']
    print(f"  100-slider: true_sl={s100['true_slide']:.4f} r>=.95={s100['true_r95']:.4f} "
          f"true_t={s100['true_tot_t']:.4f} M_max={s100['M_max']:.4f} "
          f"sym_sl={s100['nnls_yield_sym']['sr_sld_hat']:.4f} rw_sl={s100['nnls_r_weighted']['sr_sld_hat']:.4f}")
    rik = syn['raw_ik_nonidentifiability']
    assert rik['eta_bg_1'] > 0 and rik['eta_bg_2'] > 0 and rik['min_fn_1'] > 0 and rik['min_fn_2'] > 0
    assert rik['max_sigma_diff'] < 1e-12 and rik['sC_ratio_max_err'] < 1e-12
    print(f"  2-particle raw-IK non-identifiability (Thm 3b): max|sigma1-sigma2|={rik['max_sigma_diff']:.2e}, "
          f"sC2/sC1={rik['sC2_t0']/rik['sC1_t0']:.4f} (min fn1={rik['min_fn_1']:.3f}>0, min fn2={rik['min_fn_2']:.3f}>0)")
    svw = syn['static_vw_vs_ik']
    assert abs(svw[-1]['s_res'] - svw[-1]['sC']) < 1e-12
    print(f"  3-contact static VW-vs-IK (F_C=0, s_res=sC=1.0): IK=(n=1.0, t=0.0) vs "
          f"VW(RnA=1000)=(n={svw[-1]['sr_n']:.4f}, t={svw[-1]['sr_t']:.4f})")

    check_fresh_2d()
    check_fresh_3d()
    check_full_cycles()
    check_delta_r_vw_ik()
    check_substep_convergence_json()
    check_alternative_protocols_and_dissipation()

    for fn in ['conv_part1.json', 'conv_part2.json']:
        p = os.path.join(HERE, fn)
        if os.path.exists(p):
            d = json.load(open(p))
            print(f"\nLoaded {fn}: keys={list(d.keys())}")
    print("\nALL REPRODUCTION CHECKS PASSED.")


if __name__ == '__main__':
    main()
