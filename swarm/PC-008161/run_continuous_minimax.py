"""Continuous minimax optimization of T_max = max(sig_PB, sig_PS, sig_BS, sig_H0) across all
dark-sector classes for PC-008161.

Usage:
  python3 run_continuous_minimax.py          # Run full continuous minimax suite (~45 min on 2 cores)
  python3 run_continuous_minimax.py --verify # Verify & polish all key optima + frontiers (~90s on 2 cores)
"""
import argparse
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
from scipy.optimize import minimize, minimize_scalar

OUT_DIR = os.path.dirname(os.path.abspath(__file__))
if OUT_DIR not in sys.path:
    sys.path.insert(0, OUT_DIR)

from dark_sector_models import check_physical_validity, solve_growth_ide, compute_sigma8_and_S8
from likelihoods import FastCosmoLikelihoods, tension_sigma
from run_full_suite import eval_point, growth_bundle, D0_REF, S8_PLANCK_REF, Y05_PLANCK_REF


def fit_fast(lk, parts, kw, x0, wb_f=0.02236):
    fit_wb = ('cmb' in parts)
    nc = ('cmb' in parts); nb = ('bao' in parts); ns = ('sn' in parts)
    idx = [0 if p == 'cmb' else 1 if p == 'bao' else 2 for p in parts]
    if fit_wb:
        sc = np.array([0.001, 0.02, 0.04]); off = np.array([0.02236, 0.12, 0.70])
        bnd = [(-7.0, 9.0), (-4.9, 11.4), (-4.9, 6.2)]
    else:
        sc = np.array([0.02, 0.04]); off = np.array([0.12, 0.70])
        bnd = [(-4.9, 11.4), (-4.9, 6.2)]

    def obj(u):
        x = off + sc * u
        v = (lk.evaluate(x[0], x[1], x[2], need_cmb=nc, need_bao=nb, need_sn=ns, **kw)
             if fit_wb else lk.evaluate(wb_f, x[0], x[1], need_cmb=nc, need_bao=nb, need_sn=ns, **kw))
        return sum(v[i] for i in idx)

    u0 = np.clip((np.asarray(x0, dtype=float) - off) / sc, [b[0] + 0.05 for b in bnd], [b[1] - 0.05 for b in bnd])
    r = minimize(obj, u0, method='L-BFGS-B', bounds=bnd,
                 options={'ftol': 1e-6, 'gtol': 1e-3, 'eps': 1e-5, 'maxiter': 45})
    if r.fun > 1e8:
        r = minimize(obj, u0, method='Nelder-Mead', options={'xatol': 1e-3, 'fatol': 1e-2, 'maxiter': 80})
    bx = off + sc * r.x
    return float(r.fun), ((float(bx[0]), float(bx[1]), float(bx[2])) if fit_wb else (wb_f, float(bx[0]), float(bx[1])))


def fast_max_sig(lk, kw, state):
    cmb_m = kw.get('cmb_mode', 'Plc4D')
    wb_f = 0.02237 if 'P18' in cmb_m else 0.02236
    x_def3 = [wb_f, 0.125, 0.710]

    cp, xp = fit_fast(lk, ['cmb'], kw, state.get('xp', x_def3), wb_f)
    if cp > 1e8:
        for alt in ([wb_f, 0.145, 0.72], [wb_f, 0.095, 0.70], [wb_f, 0.120, 0.68]):
            cp, xp = fit_fast(lk, ['cmb'], kw, alt, wb_f)
            if cp < 1e8: break
        if cp > 1e8: return 100.0
    cb, xb = fit_fast(lk, ['bao'], kw, state.get('xb', [xp[1], xp[2]]), wb_f)
    if cb > 1e8:
        cb, xb = fit_fast(lk, ['bao'], kw, [xp[1], xp[2]], wb_f)
        if cb > 1e8: return 100.0
    cs, xs = fit_fast(lk, ['sn'], kw, state.get('xs', [xp[1], xp[2]]), wb_f)
    if cs > 1e8:
        cs, xs = fit_fast(lk, ['sn'], kw, [xp[1], xp[2]], wb_f)
        if cs > 1e8: return 100.0

    cpb, xpb = fit_fast(lk, ['cmb', 'bao'], kw, state.get('xpb', list(xp)), wb_f)
    cps, xps = fit_fast(lk, ['cmb', 'sn'], kw, state.get('xps', list(xp)), wb_f)
    cbs, xbs = fit_fast(lk, ['bao', 'sn'], kw, state.get('xbs', [0.5 * (xb[1] + xs[1]), 0.5 * (xb[2] + xs[2])]), wb_f)
    cj, xj = fit_fast(lk, ['cmb', 'bao', 'sn'], kw, state.get('xj', list(xpb)), wb_f)
    if max(cpb, cps, cbs, cj) > 1e8:
        return 100.0

    state['xp'] = list(xp); state['xb'] = [xb[1], xb[2]]; state['xs'] = [xs[1], xs[2]]
    state['xpb'] = list(xpb); state['xps'] = list(xps); state['xbs'] = [xbs[1], xbs[2]]; state['xj'] = list(xj)

    sig_PB = tension_sigma(max(0.0, cpb - cp - cb), 2)
    sig_PS = tension_sigma(max(0.0, cps - cp - cs), 2)
    sig_BS = tension_sigma(max(0.0, cbs - cb - cs), 2)
    sig_H0 = abs(xj[2] * 100.0 - 73.17) / 0.86
    return float(max(sig_PB, sig_PS, sig_BS, sig_H0))


def full_polish_eval(lk, kw, include_local=True, prescription='geodesic'):
    ev = eval_point(lk, kw, do_growth=True, prescription=prescription, do_shape_BS=True, n_starts=3, maxiter=220)
    if ev is None:
        return None
    if include_local and abs(kw.get('xi', 0.0)) > 1e-9 and prescription == 'geodesic':
        gb_loc = growth_bundle(
            lk, ev['wb'], ev['wc'], ev['wc_early'], ev['H0'] / 100.0,
            kernel=kw.get('kernel', 'Qc'), xi=kw.get('xi', 0.0), w=kw.get('w', -1.0),
            wa=kw.get('wa', 0.0), a_on=kw.get('a_on', 0.0),
            xi1=kw.get('xi1', None), z_t=kw.get('z_t', None), prescription='local'
        )
        ev['S8_local'] = gb_loc['S8']
        ev['Y05_local'] = gb_loc['Y05_ratio_P18']
        ev['chi2_fs8_local'] = gb_loc['chi2_fs8']
    chk = check_physical_validity(
        ev['wb'], ev['wc'], ev['H0'] / 100.0,
        kernel=kw.get('kernel', 'Qc'), xi=kw.get('xi', 0.0), w=kw.get('w', -1.0),
        wa=kw.get('wa', 0.0), a_on=kw.get('a_on', 0.0),
        xi1=kw.get('xi1', None), z_t=kw.get('z_t', None)
    )
    ev['f_de_early'] = chk['f_de_early']
    ev['pos_ok'] = chk['pos_ok']
    ev['doom_ok'] = chk['doom_ok']
    return ev


def run_extra_job(job):
    kind = job[0]
    lk = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    if kind == 'freew':
        _, cm, ce, zlbl, a_on, kernel, rest, a_s, xi_s = job
        key = f'freew_{cm}_c{ce}_zon{zlbl}_{kernel}_neg_{rest}'
        xi_lo, xi_hi = (-0.25, 0.0) if (a_on == 0.0 and kernel != 'Qde') else (-0.75, 0.0)
        w_lo, w_hi = (-1.50, -1.001) if rest == 'doom' else (-1.50, -0.50)
        w0 = -1.008 if rest == 'doom' else -0.992
        s0 = [a_s, xi_s, w0]
        st = {}
        def obj(p):
            a, xi, w = float(p[0]), float(p[1]), float(p[2])
            if not (0.86 <= a <= 1.04 and xi_lo <= xi <= xi_hi and w_lo <= w <= w_hi): return 100.0
            return fast_max_sig(lk, {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': w, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}, st)
        step_xi = max(0.002, 0.18 * abs(xi_s))
        simp = np.array([s0, [s0[0]+0.006, s0[1], s0[2]], [s0[0], max(xi_lo+1e-5, s0[1]-step_xi), s0[2]], [s0[0], s0[1], w0-0.025]])
        r = minimize(obj, s0, method='Nelder-Mead', options={'initial_simplex': simp, 'xatol': 5e-4, 'fatol': 3e-3, 'maxiter': 35})
        a, xi, w = [float(v) for v in r.x]
        presc = 'fluid' if (rest == 'doom' and abs(w + 1.0) > 5e-4) else 'geodesic'
        ev = full_polish_eval(lk, {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': w, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce},
                              include_local=False, prescription=presc)
        if ev is not None:
            ev.update({'alpha': a, 'xi': xi, 'w': w, 'prescription': presc})
            if presc == 'fluid':
                gb_g = growth_bundle(lk, ev['wb'], ev['wc'], ev['wc_early'], ev['H0']/100.0,
                                     kernel=kernel, xi=xi, w=w, a_on=a_on, prescription='geodesic')
                ev['S8_geo'] = gb_g['S8']; ev['chi2_fs8_geo'] = gb_g['chi2_fs8']; ev['Y05_geo'] = gb_g['Y05_ratio_P18']
        return (key, ev)
    elif kind == 'sw':
        _, cm, ce, zlbl, a_on, kernel, a_s, xi_s = job
        key = f'sw_minimax_{cm}_c{ce}_zon{zlbl}_{kernel}'
        xi_lo, xi_hi = (-0.25, 0.25) if (a_on == 0.0 and kernel != 'Qde') else (-0.65, 0.65)
        s0 = [a_s, xi_s, 0.5 * xi_s, 1.2]
        st = {}
        def obj(p):
            a, x1, x2, zt = float(p[0]), float(p[1]), float(p[2]), float(p[3])
            if not (0.86 <= a <= 1.04 and xi_lo <= x1 <= xi_hi and -0.65 <= x2 <= 0.65 and 0.05 <= zt <= 5.0): return 100.0
            return fast_max_sig(lk, {'alpha': a, 'kernel': kernel, 'xi': x2, 'xi1': x1, 'z_t': zt, 'w': -1.0, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}, st)
        r = minimize(obj, s0, method='Nelder-Mead', options={'xatol': 5e-4, 'fatol': 3e-3, 'maxiter': 35})
        a, x1, x2, zt = [float(v) for v in r.x]
        ev = full_polish_eval(lk, {'alpha': a, 'kernel': kernel, 'xi': x2, 'xi1': x1, 'z_t': zt, 'w': -1.0, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce})
        if ev is not None:
            ev.update({'alpha': a, 'xi1': x1, 'xi2': x2, 'z_t': zt, 'z_on': zlbl})
        return (key, ev)
    elif kind == 'mom_checks':
        # Recompute momentum-exchange candidate (both power and thomson, with and without dn_s=+0.023 tilt)
        ev_base = eval_point(lk, {'alpha': 0.9759, 'w': -0.970, 'cmb_mode': 'Plc4D_EDE', 'c_ede_wc': 2.38},
                             do_growth=True, prescription='geodesic', do_shape_BS=True, n_starts=3, maxiter=220)
        rows = []
        for mode, gvals in [('power', [0.0, 0.08, 0.10]), ('thomson', [0.30, 0.35, 0.42, 0.45])]:
            for gval in gvals:
                for ns in [0.965, 0.988]:
                    g = solve_growth_ide(ev_base['wb'], ev_base['wc'], ev_base['H0']/100.0,
                                         w=-0.970, prescription='momentum', gamma_drag=gval, drag_mode=mode,
                                         z_eval=(0.0, 0.38, 0.5, 0.51, 0.698, 1.48), rtol=1e-7, atol=1e-9)
                    sb = compute_sigma8_and_S8(g, ev_base['wb'], ev_base['wc_early'], ev_base['H0']/100.0,
                                               D0_ref=D0_REF, n_s=ns, n_s_ref=0.965, z_lens=0.5)
                    fs8_4 = sb['fs8_z'][[1, 3, 4, 5]]
                    rows.append({
                        'drag_mode': mode, 'gamma_drag': gval, 'n_s': ns,
                        'sigma8': sb['sigma8'], 'S8': sb['S8'],
                        'Y05_ratio_P18': sb['S8_zl_raw'] / Y05_PLANCK_REF,
                        'chi2_fs8': float(lk.chi2_fs8(fs8_4)),
                    })
        return ('momentum_escape_hatch_verified', {'base': ev_base, 'drag_table': rows})
    elif kind == 'frontiers_and_fixes':
        out = {}
        # 1. alpha1_Qtot_10 fixed
        cands = []
        for xi in np.linspace(-0.20, 0.005, 19):
            v = fast_max_sig(lk, {'alpha': 1.0, 'kernel': 'Qtot', 'xi': float(xi), 'w': -1.0, 'a_on': 1.0/11.0, 'cmb_mode': 'Plc4D'}, {})
            if v < 50.0: cands.append((v, float(xi)))
        cands.sort()
        xi0 = cands[0][1]
        r = minimize_scalar(
            lambda xi: fast_max_sig(lk, {'alpha': 1.0, 'kernel': 'Qtot', 'xi': float(xi), 'w': -1.0, 'a_on': 1.0/11.0, 'cmb_mode': 'Plc4D'}, {}),
            bounds=(max(-0.25, xi0 - 0.03), min(0.006, xi0 + 0.03)), method='bounded', options={'xatol': 1e-5}
        )
        ev = full_polish_eval(lk, {'alpha': 1.0, 'kernel': 'Qtot', 'xi': float(r.x), 'w': -1.0, 'a_on': 1.0/11.0, 'cmb_mode': 'Plc4D'})
        ev.update({'alpha': 1.0, 'xi': float(r.x), 'kernel': 'Qtot', 'z_on': '10'})
        out['alpha1_Qtot_10'] = ev

        # 2. z_on transition for Qc(w=-1, Plc4D c_EDE=0)
        z_rows = []
        for z_on, s0 in [(10.0, [0.9807, -0.0155]), (30.0, [0.9777, -0.0132]), (100.0, [0.9610, -0.0272]),
                         (300.0, [0.9504, -0.0286]), (1090.0, [0.9428, -0.0258])]:
            a_on = 0.0 if z_on >= 1089.0 else 1.0 / (1.0 + z_on)
            ev = full_polish_eval(lk, {'alpha': s0[0], 'kernel': 'Qc', 'xi': s0[1], 'w': -1.0, 'a_on': a_on, 'cmb_mode': 'Plc4D'})
            ev.update({'z_on': z_on, 'a_on': a_on, 'alpha': s0[0], 'xi': s0[1]})
            z_rows.append(ev)
        out['zon_transition_Qc_c0'] = z_rows

        # 3. Frontiers (re-verify exact polished values at key xi points)
        front_specs = [
            ('frontier_Qc_aon0_c0', 'Plc4D', 0.0, 'Qc', 0.0,
             [(0.9719, -0.008), (0.9610, -0.014), (0.9543, -0.018), (0.9496, -0.021), (0.9452, -0.024), (0.9427, -0.02595), (0.9372, -0.030)]),
            ('frontier_Qtot_aon0_c0', 'Plc4D', 0.0, 'Qtot', 0.0,
             [(0.9682, -0.010), (0.9573, -0.016), (0.9509, -0.020), (0.9444, -0.02453), (0.9401, -0.028)]),
            ('frontier_Qc_aon0_c238', 'Plc4D_EDE', 2.38, 'Qc', 0.0,
             [(0.9494, -0.0133), (0.9384, -0.017), (0.9309, -0.020), (0.9234, -0.023), (0.9160, -0.026)]),
            ('frontier_Qc_zon10_c238', 'Plc4D_EDE', 2.38, 'Qc', 1.0/11.0,
             [(0.9687, -0.024), (0.9637, -0.045), (0.9583, -0.065), (0.9488, -0.085), (0.9373, -0.110)]),
        ]
        for tag, cm, ce, kernel, a_on, pts in front_specs:
            frows = []
            for a_v, xi_v in pts:
                ev = full_polish_eval(lk, {'alpha': a_v, 'kernel': kernel, 'xi': xi_v, 'w': -1.0, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce})
                ev.update({'alpha': a_v, 'xi': xi_v})
                frows.append(ev)
            out[tag] = frows

        # 4. Cross-checks on Plc4D_P18 and pp1657_SH0ES
        lk16 = FastCosmoLikelihoods(sn_mode='pp1657_SH0ES')
        cc = {}
        for name, use16, kw in [
            ('Qc_aon0_c0_P18', False, {'alpha': 0.9427, 'kernel': 'Qc', 'xi': -0.02595, 'w': -1.0, 'a_on': 0.0, 'cmb_mode': 'Plc4D_P18'}),
            ('Qc_aon0_c0_pp1657', True, {'alpha': 0.9427, 'kernel': 'Qc', 'xi': -0.02595, 'w': -1.0, 'a_on': 0.0, 'cmb_mode': 'Plc4D'}),
            ('Qtot_aon0_c0_P18', False, {'alpha': 0.9444, 'kernel': 'Qtot', 'xi': -0.02453, 'w': -1.0, 'a_on': 0.0, 'cmb_mode': 'Plc4D_P18'}),
            ('Qtot_aon0_c0_pp1657', True, {'alpha': 0.9444, 'kernel': 'Qtot', 'xi': -0.02453, 'w': -1.0, 'a_on': 0.0, 'cmb_mode': 'Plc4D'}),
            ('Qc_aon0_c1_pp1657', True, {'alpha': 0.9435, 'kernel': 'Qc', 'xi': -0.02020, 'w': -1.0, 'a_on': 0.0, 'cmb_mode': 'Plc4D_EDE', 'c_ede_wc': 1.0}),
        ]:
            ev = eval_point(lk16 if use16 else lk, kw, do_growth=True, prescription='geodesic', do_shape_BS=False, n_starts=3, maxiter=220)
            ev.update({'alpha': kw['alpha'], 'xi': kw['xi']})
            cc[name] = ev
        out['crosschecks'] = cc
        return ('frontiers_and_fixes', out)


def refresh_results_final_fs8():
    """Update pre-fix chi2_fs8 values in results_final.json using the fixed dense_output derivative."""
    p = os.path.join(OUT_DIR, 'results_final.json')
    if not os.path.exists(p):
        return
    lk = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    data = json.load(open(p))
    # Refresh exp2 cede_sweep drag_check, exp3 freew_minimax, exp4 pert_comparison
    for row in data.get('exp2_momentum', {}).get('cede_sweep', []):
        for dc in row.get('drag_check', []):
            gb = growth_bundle(lk, row['wb'], row['wc'], row['wc_early'], row['H0']/100.0,
                               w=row['w'], prescription='momentum', gamma_drag=dc['gamma_drag'])
            dc['fs8'] = gb['fs8']; dc['chi2_fs8'] = gb['chi2_fs8']
    for fk, ev in data.get('exp3_ide', {}).get('freew_minimax', {}).items():
        if not isinstance(ev, dict) or 'wb' not in ev: continue
        k = 'Qc' if '_Qc_' in fk else ('Qde' if '_Qde_' in fk else 'Qtot')
        gb = growth_bundle(lk, ev['wb'], ev['wc'], ev['wc_early'], ev['H0']/100.0,
                           kernel=k, xi=ev['xi'], w=ev['w'], a_on=1.0/11.0, prescription=ev['prescription'])
        ev['fs8'] = gb['fs8']; ev['chi2_fs8'] = gb['chi2_fs8']
    for row in data.get('exp4_sw_pert', {}).get('pert_comparison', []):
        # Reconstruct wc0 from Om0
        h = 0.69; wb = 0.02237
        wc0 = row['Om0'] * h**2 - wb - 0.06/93.14
        gb = growth_bundle(lk, wb, wc0, 0.120, h, kernel=row['kernel'], xi=row['xi'], w=row['w'],
                           a_on=1.0/11.0, prescription=row['prescription'])
        row['fs8'] = gb['fs8']; row['chi2_fs8'] = gb['chi2_fs8']
    data['fs8_fixed_dense_output'] = True
    with open(p, 'w') as f:
        json.dump(data, f, indent=2)
    print("Refreshed chi2_fs8 in results_final.json using fixed dense_output derivative.", flush=True)


def main():
    t0 = time.time()
    out_path = os.path.join(OUT_DIR, 'results_continuous_minimax.json')
    merged = {}
    if os.path.exists(out_path):
        prev = json.load(open(out_path))
        if 'stage1_wm1_and_baselines' in prev:
            merged['stage1_wm1_and_baselines'] = prev['stage1_wm1_and_baselines']
    extra_jobs = [
        ('frontiers_and_fixes',),
        ('mom_checks',),
        # Continuous 3D free-w minimax for key z_on=z* & z_on=10 classes
        ('freew', 'Plc4D', 0.0, 'z*', 0.0, 'Qc', 'doom', 0.9427, -0.02595),
        ('freew', 'Plc4D', 0.0, 'z*', 0.0, 'Qc', 'free', 0.9427, -0.02595),
        ('freew', 'Plc4D', 0.0, 'z*', 0.0, 'Qtot', 'free', 0.9444, -0.02453),
        ('freew', 'Plc4D', 0.0, '10', 1.0/11.0, 'Qc', 'free', 0.9808, -0.01540),
        ('freew', 'Plc4D', 0.0, '10', 1.0/11.0, 'Qde', 'free', 0.9840, -0.06412),
        ('freew', 'Plc4D_EDE', 2.38, 'z*', 0.0, 'Qc', 'doom', 0.9494, -0.01327),
        ('freew', 'Plc4D_EDE', 2.38, 'z*', 0.0, 'Qc', 'free', 0.9494, -0.01327),
        # Continuous 4D 2-stage sign-switching minimax (true T_max objective!)
        ('sw', 'Plc4D', 0.0, 'z*', 0.0, 'Qc', 0.9427, -0.02595),
        ('sw', 'Plc4D', 0.0, '10', 1.0/11.0, 'Qc', 0.9808, -0.01540),
        ('sw', 'Plc4D', 0.0, '10', 1.0/11.0, 'Qde', 0.9840, -0.06412),
        ('sw', 'Plc4D_EDE', 2.38, 'z*', 0.0, 'Qc', 0.9494, -0.01327),
        ('sw', 'Plc4D_EDE', 2.38, '10', 1.0/11.0, 'Qc', 0.9687, -0.02371),
    ]
    merged['stage2_extensions'] = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_extra_job, j) for j in extra_jobs]
        for f in as_completed(futs):
            k, v = f.result()
            merged['stage2_extensions'][k] = v
            if isinstance(v, dict) and 'max_sig_full' in v:
                extra = f" w={v['w']:.3f}" if 'w' in v else (f" xi1={v['xi1']:+.3f} xi2={v['xi2']:+.3f} zt={v['z_t']:.2f}" if 'xi1' in v else "")
                print(f"[{time.time()-t0:5.1f}s] {k:40s}: maxF={v['max_sig_full']:.3f}s (PB={v['sig_PB']:.2f},PS={v['sig_PS']:.2f},BS={v['sig_BS']:.2f},H0={v['sig_H0_86']:.2f}) a={v['alpha']:.4f}{extra} H0={v['H0']:.2f} S8={v['S8']:.3f} fs8={v['chi2_fs8']:.2f}", flush=True)
            else:
                print(f"[{time.time()-t0:5.1f}s] {k}: DONE", flush=True)

    # Patch fixed alpha1_Qtot_10 into stage1 block so merged JSON is 100% consistent
    if 'stage1_wm1_and_baselines' in merged and 'frontiers_and_fixes' in merged['stage2_extensions']:
        merged['stage1_wm1_and_baselines']['alpha1_Qtot_10'] = merged['stage2_extensions']['frontiers_and_fixes']['alpha1_Qtot_10']

    refresh_results_final_fs8()
    out_path = os.path.join(OUT_DIR, 'results_continuous_minimax.json')
    with open(out_path, 'w') as f:
        json.dump(merged, f, indent=2)
    print(f"Saved {out_path} in {time.time()-t0:.1f}s", flush=True)


if __name__ == '__main__':
    main()
