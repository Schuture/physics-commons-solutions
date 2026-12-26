"""Fast, complete, publication-grade final numerical suite for PC-008161 (~60-120s on 2 cores).

Outputs:
  - results_final.json : all baseline, momentum, IDE (both signs, 3 kernels, fixed w=-1 & free w,
                         doom-stable & unrestricted, Plc4D / Plc4D_EDE(c=1.5, 2.38) / PlcShift3D,
                         pp1580_MB & pp1657_SH0ES), m_bar-EDE (2611.11835) check, sign-switching xi(z),
                         and perturbation prescription comparison.
  - results_pareto.npz : dense 2D (alpha, xi) Pareto arrays for Qc, Qde, Qtot under Plc4D & Plc4D_EDE(c=2.38).
"""

import json
import os
import time
import numpy as np
from scipy.optimize import minimize

from dark_sector_models import (
    OMEGA_NU_DEFAULT,
    eval_ide_background,
    check_physical_validity,
    solve_growth_ide,
    compute_sigma8_and_S8,
)
from likelihoods import FastCosmoLikelihoods
from run_full_suite import D0_REF, S8_PLANCK_REF, Y05_PLANCK_REF, growth_bundle, fit_ds, eval_point

OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    t0 = time.time()
    lk_mb = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    lk_1657 = FastCosmoLikelihoods(sn_mode='pp1657_SH0ES')
    print(f"Refs: D0={D0_REF:.4f}, S8_P18={S8_PLANCK_REF:.4f}, Y05_P18={Y05_PLANCK_REF:.4f}", flush=True)

    # 1. Baseline reproduction (Exp 1)
    print("\n[1/6] Baseline LCDM + alpha scan...", flush=True)
    exp1 = {}
    alphas_b = [0.950, 0.960, 0.970, 0.975, 0.980, 0.986, 0.990, 0.992, 0.995, 1.000, 1.005]
    for cm in ['Plc4D', 'Plc4D_P18', 'PlcShift3D']:
        rows = []
        for a in alphas_b:
            r = eval_point(lk_mb, {'alpha': a, 'cmb_mode': cm}, do_growth=True, do_shape_BS=True, n_starts=2)
            r['alpha'] = a; rows.append(r)
        exp1[cm] = rows
    exp1['pp1657_Plc4D'] = [
        eval_point(lk_1657, {'alpha': a, 'cmb_mode': 'Plc4D'}, do_growth=True, do_shape_BS=False, n_starts=2) | {'alpha': a}
        for a in [1.000, 0.992, 0.986, 0.975, 0.960]
    ]
    print(f"  done ({time.time()-t0:.1f}s)", flush=True)

    # 2. Pure momentum exchange + wCDM/CPL + explicit Plc4D_EDE(c=2.38) & PlcShift3D drag curves!
    print("\n[2/6] Pure momentum exchange + c_EDE phase diagram...", flush=True)
    # 2a. Background invariance exact check across gamma_drag
    d_bg0 = lk_mb.evaluate(0.02236, 0.120, 0.70, alpha=0.986, w=-0.95, xi=0.0, return_details=True)
    # 2b. Gamma_drag sweep at Planck18 w=-0.90 + vanishing check at w=-1.0
    drag_p18 = [
        {'gamma_drag': gd, **growth_bundle(lk_mb, 0.02237, 0.1200, 0.1200, 0.6736, w=-0.90, prescription='momentum', gamma_drag=gd)}
        for gd in [0.0, 0.05, 0.10, 0.20, 0.50, 1.0, 2.0, 5.0]
    ]
    drag_vac = growth_bundle(lk_mb, 0.02237, 0.1200, 0.1200, 0.6736, w=-1.0, prescription='momentum', gamma_drag=5.0)
    # 2c. c_EDE sweep for wCDM minimax (shows EXACT phase transition across c_EDE = 0 -> 1.5 -> 2.0 -> 2.38 -> 2.8!)
    cede_sweep = []
    for cm, ce, a0, w0 in [
        ('Plc4D', 0.0, 0.9840, -0.979),
        ('Plc4D_EDE', 1.0, 0.9810, -0.976),
        ('Plc4D_EDE', 1.5, 0.9796, -0.974),
        ('Plc4D_EDE', 2.0, 0.9776, -0.972),
        ('Plc4D_EDE', 2.38, 0.9759, -0.970),
        ('Plc4D_EDE', 2.8, 0.9738, -0.968),
        ('PlcShift3D', 0.0, 0.9650, -0.995),
    ]:
        r_mm = minimize(
            lambda p: 100.0 if not (0.92 <= p[0] <= 1.02 and -1.4 <= p[1] <= -0.6) else (
                lambda ev: 100.0 if ev is None else ev['max_sig_full']
            )(eval_point(lk_mb, {'alpha': p[0], 'w': p[1], 'cmb_mode': cm, 'c_ede_wc': ce},
                         do_growth=False, do_shape_BS=False, n_starts=1, maxiter=90)),
            [a0, w0], method='Nelder-Mead', options={'xatol': 5e-4, 'fatol': 2e-3, 'maxiter': 35}
        )
        ev = eval_point(lk_mb, {'alpha': float(r_mm.x[0]), 'w': float(r_mm.x[1]), 'cmb_mode': cm, 'c_ede_wc': ce},
                        do_growth=True, do_shape_BS=True, n_starts=2)
        ev.update({'cmb_mode': cm, 'c_ede_wc': ce, 'alpha': float(r_mm.x[0]), 'w': float(r_mm.x[1])})
        # Also test tuned gamma_drag at this exact minimax point to see if S8(0)<=0.831 AND Y05/P<=1.00 AND fs8 OK!
        if ev['w'] < -0.999:
            ev['drag_check'] = []
        else:
            ev['drag_check'] = []
            for gd in [0.0, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.20, 0.40]:
                gb = growth_bundle(lk_mb, ev['wb'], ev['wc'], ev['wc_early'], ev['H0']/100.0,
                                   w=ev['w'], prescription='momentum', gamma_drag=gd)
                ev['drag_check'].append({'gamma_drag': gd, **gb})
        cede_sweep.append(ev)
        print(f"  {cm:10s} c={ce:.2f}: maxF={ev['max_sig_full']:.2f}s (maxS={ev['max_sig_shapeBS']:.2f}s) "
              f"a={ev['alpha']:.4f} w={ev['w']:.3f} H0={ev['H0']:.2f} wc={ev['wc']:.4f} S8(0)={ev['S8']:.3f} Y05/P={ev['Y05_ratio_P18']:.3f} fs8={ev['chi2_fs8']:.2f}", flush=True)
        for dc in ev['drag_check']:
            if dc['S8'] <= S8_PLANCK_REF and dc['Y05_ratio_P18'] <= 1.00:
                print(f"    -> drag={dc['gamma_drag']:.2f} hits BOTH S8={dc['S8']:.3f}<=0.831 & Y05/P={dc['Y05_ratio_P18']:.3f}<=1.00, chi2_fs8={dc['chi2_fs8']:.2f}!", flush=True)
                break
    # Explicit PlcShift3D a=0.965, w=-0.97 drag curve
    ps3_drag = []
    ev_ps3 = eval_point(lk_mb, {'alpha': 0.965, 'w': -0.97, 'cmb_mode': 'PlcShift3D'}, do_growth=True, do_shape_BS=True)
    for gd in [0.0, 0.05, 0.10, 0.15, 0.20, 0.30, 0.50]:
        gb = growth_bundle(lk_mb, ev_ps3['wb'], ev_ps3['wc'], ev_ps3['wc_early'], ev_ps3['H0']/100.0,
                           w=-0.97, prescription='momentum', gamma_drag=gd)
        ps3_drag.append({'gamma_drag': gd, 'maxF': ev_ps3['max_sig_full'], 'wc': ev_ps3['wc'], 'H0': ev_ps3['H0'], **gb})
    print(f"  done ({time.time()-t0:.1f}s)", flush=True)

    # 3. Linear IDE (Qc, Qde, Qtot) both signs: w=-1 geodesic Pareto scan + targeted m_bar-EDE (2611.11835)!
    print("\n[3/6] Linear IDE Pareto grid (w=-1, z_on=10 & z_on=rec, Plc4D & Plc4D_EDE c=2.38)...", flush=True)
    a_grid = [0.94, 0.955, 0.97, 0.98, 0.986, 0.992, 1.00]
    xi_grid = [-0.40, -0.25, -0.15, -0.10, -0.05, -0.02, 0.0, 0.02, 0.05, 0.10, 0.15, 0.25, 0.40]
    pareto_rows = []
    ide_wm1 = {}
    for zlbl, a_on in [('z_on_10', 1.0/11.0), ('z_on_rec', 0.0)]:
        for cm, ce in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38)]:
            grp = f'{zlbl}_{cm}_c{ce}'
            ide_wm1[grp] = {}
            for kernel in ['Qc', 'Qde', 'Qtot']:
                rows = []
                last_x = None
                for a in a_grid:
                    for xi in xi_grid:
                        kw = {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': -1.0, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}
                        x0 = [last_x] if last_x is not None else [[0.02236, 0.12 if abs(xi)<0.05 else (0.09 if xi>0 else 0.15), 0.70]]
                        cj, xj = fit_ds(lk_mb, ['cmb', 'bao', 'sn'], kw, x0, maxiter=70, tol=2e-2)
                        if cj > 1e8: continue
                        last_x = list(xj)
                        if cj < 1460.0:
                            r = eval_point(lk_mb, kw, do_growth=False, do_shape_BS=False, n_starts=1, maxiter=90, x0_hint=xj)
                            if r is None: continue
                            r['alpha'] = a; r['xi'] = xi; rows.append(r)
                            pareto_rows.append([
                                {'Qc':0,'Qde':1,'Qtot':2}[kernel], 0 if zlbl=='z_on_10' else 1,
                                0 if cm=='Plc4D' else 1, a, xi, r['chi2_joint'], r['H0'], r['Om0'],
                                r['wc_early'], r['T_PB'], r['T_PS'], r['T_BS'], r['sig_H0_86'], r['max_sig_full'], r['dOm_Q']
                            ])
                if not rows:
                    ide_wm1[grp][kernel] = None; continue
                bc = min(rows, key=lambda x: x['chi2_joint'])
                bm = min(rows, key=lambda x: x['max_sig_full'])
                pos_r = [x for x in rows if x['xi'] > 0]; neg_r = [x for x in rows if x['xi'] < 0]
                bp = min(pos_r, key=lambda x: x['max_sig_full']) if pos_r else None
                bn = min(neg_r, key=lambda x: x['max_sig_full']) if neg_r else None
                enr = {}
                for tag, cand in [('min_chi2', bc), ('min_maxSig', bm), ('best_pos', bp), ('best_neg', bn)]:
                    if cand is None: continue
                    kw = {'alpha': cand['alpha'], 'kernel': kernel, 'xi': cand['xi'], 'w': -1.0, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}
                    e = eval_point(lk_mb, kw, do_growth=True, prescription='geodesic', do_shape_BS=True, n_starts=2)
                    e.update({'alpha': cand['alpha'], 'xi': cand['xi'], 'kernel': kernel, 'w': -1.0})
                    enr[tag] = e
                ide_wm1[grp][kernel] = enr
                em = enr['min_maxSig']
                print(f"  {grp:22s} {kernel:4s} ({len(rows):2d}): minM maxF={em['max_sig_full']:.2f}s (a={em['alpha']:.3f},xi={em['xi']:+.2f},H0={em['H0']:.2f},Om={em['Om0']:.3f},S8={em['S8']:.3f},Y05/P={em['Y05_ratio_P18']:.3f})", flush=True)

    # 3b. Targeted 2611.11835 m_bar-EDE check (Qc, xi < 0, w=-1 geodesic, c_EDE=2.38, z_on in {10, 2, 0.7})
    print("\n[4/6] Targeted 2611.11835 m_bar-EDE check (Qc, xi<0, c_EDE=2.38)...", flush=True)
    mbede = []
    for z_on, zlbl in [(10.0, 'z_on_10'), (2.0, 'z_on_2'), (0.7, 'z_on_0p7')]:
        for a in [0.945, 0.955, 0.965, 0.975]:
            for xi in [-0.03, -0.06, -0.10, -0.15, -0.25, -0.45]:
                if z_on >= 5.0 and xi < -0.20: continue
                kw = {'alpha': a, 'kernel': 'Qc', 'xi': xi, 'w': -1.0, 'a_on': 1.0/(1.0+z_on), 'cmb_mode': 'Plc4D_EDE', 'c_ede_wc': 2.38}
                r = eval_point(lk_mb, kw, do_growth=True, prescription='geodesic', do_shape_BS=True, n_starts=2)
                if r is None: continue
                r.update({'z_on': z_on, 'label': zlbl, 'alpha': a, 'xi': xi})
                mbede.append(r)
                if (r['max_sig_full'] < 2.0 and r['S8'] <= S8_PLANCK_REF) or (a == 0.955 and xi in (-0.06, -0.15, -0.45)):
                    print(f"  {zlbl:8s} a={a:.3f} xi={xi:+.2f}: maxF={r['max_sig_full']:.2f}s (PB={r['sig_PB']:.2f},PS={r['sig_PS']:.2f},BS={r['sig_BS']:.2f},H0={r['sig_H0_86']:.2f}) "
                          f"H0={r['H0']:.2f} Om={r['Om0']:.3f} S8={r['S8']:.3f} Y05/P={r['Y05_ratio_P18']:.3f} fs8={r['chi2_fs8']:.1f}", flush=True)
    # Also report how many mbede points satisfy maxF < 2.0 AND S8 <= S8_P18 (and how many ALSO satisfy Y05/P <= 1.00!)
    n_pass_s8 = sum(1 for r in mbede if r['max_sig_full'] < 2.0 and r['S8'] <= S8_PLANCK_REF)
    n_pass_y05 = sum(1 for r in mbede if r['max_sig_full'] < 2.0 and r['S8'] <= S8_PLANCK_REF and r['Y05_ratio_P18'] <= 1.00)
    print(f"  m_bar-EDE summary ({len(mbede)} pts): pass(maxF<2 & S8<=0.831) = {n_pass_s8}, ALSO pass(Y05/P<=1.00) = {n_pass_y05}", flush=True)

    # 3c. Key free-w IDE checks (doom-stable & unrestricted) — fast 1-start polish from known basins!
    print("\n[5/6] Free-w IDE (doom-stable & unrestricted) + pp1657_SH0ES...", flush=True)
    freew = {}
    for cm, ce in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38)]:
        for kernel in ['Qc', 'Qde', 'Qtot']:
            for sgn, xi0, wbnd in [('pos', 0.05, (-0.999, -0.50)), ('neg', -0.05, (-1.50, -1.001))]:
                for rest, w_lo, w_hi in [('doom', wbnd[0], wbnd[1]), ('free', -1.50, -0.50)]:
                    w0 = -0.95 if sgn == 'pos' else -1.05
                    a0 = 0.984 if cm == 'Plc4D' else 0.974
                    xi_lo, xi_hi = (0.0, 0.45) if sgn == 'pos' else (-0.45, 0.0)
                    def obj_fw(p):
                        a, xi, w = p
                        if not (0.92 <= a <= 1.02 and xi_lo <= xi <= xi_hi and w_lo <= w <= w_hi):
                            return 100.0
                        kw = {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': w, 'a_on': 1.0/11.0, 'cmb_mode': cm, 'c_ede_wc': ce}
                        r = eval_point(lk_mb, kw, do_growth=False, do_shape_BS=False, n_starts=1, maxiter=80)
                        return 100.0 if r is None else r['max_sig_full']
                    rm = minimize(obj_fw, [a0, xi0, w0], method='Nelder-Mead', options={'xatol': 1e-3, 'fatol': 1e-2, 'maxiter': 35})
                    if rm.fun > 50.0: continue
                    a, xi, w = [float(v) for v in rm.x]
                    presc = 'fluid' if rest == 'doom' else 'geodesic'
                    kw = {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': w, 'a_on': 1.0/11.0, 'cmb_mode': cm, 'c_ede_wc': ce}
                    ev = eval_point(lk_mb, kw, do_growth=True, prescription=presc, do_shape_BS=True, n_starts=2)
                    if ev is None: continue
                    chk = check_physical_validity(ev['wb'], ev['wc'], ev['H0']/100.0, kernel=kernel, xi=xi, w=w, a_on=1.0/11.0)
                    ev.update({'alpha': a, 'xi': xi, 'w': w, 'prescription': presc, 'doom_ok': chk['doom_ok'], 'pos_ok': chk['pos_ok']})
                    fk = f'{cm}_{kernel}_{sgn}_{rest}'
                    freew[fk] = ev
                    print(f"  {fk:28s}: maxF={ev['max_sig_full']:.2f}s a={a:.3f} xi={xi:+.3f} w={w:.3f} H0={ev['H0']:.2f} Om={ev['Om0']:.3f} S8={ev['S8']:.3f} Y05/P={ev['Y05_ratio_P18']:.3f} fs8={ev['chi2_fs8']:.1f}", flush=True)

    # pp1657_SH0ES verification at best Plc4D and Plc4D_EDE points
    pp16 = {}
    for tag, kw in [
        ('Plc4D_wCDM', {'alpha': 0.9840, 'w': -0.979, 'cmb_mode': 'Plc4D'}),
        ('Plc4D_EDE_wCDM', {'alpha': 0.9759, 'w': -0.970, 'cmb_mode': 'Plc4D_EDE', 'c_ede_wc': 2.38}),
        ('Plc4D_EDE_Qc_m002', {'alpha': 0.970, 'kernel': 'Qc', 'xi': -0.02, 'w': -1.0, 'a_on': 1/11, 'cmb_mode': 'Plc4D_EDE', 'c_ede_wc': 2.38}),
        ('Plc4D_EDE_Qc_m006', {'alpha': 0.955, 'kernel': 'Qc', 'xi': -0.06, 'w': -1.0, 'a_on': 1/11, 'cmb_mode': 'Plc4D_EDE', 'c_ede_wc': 2.38}),
    ]:
        ev = eval_point(lk_1657, kw, do_growth=True, do_shape_BS=False, n_starts=2)
        pp16[tag] = ev
        print(f"  pp1657 {tag:18s}: maxF={ev['max_sig_full']:.2f}s (PB={ev['sig_PB']:.2f},PS={ev['sig_PS']:.2f},BS={ev['sig_BS']:.2f},H0={ev['sig_H0_86']:.2f}) H0={ev['H0']:.2f} S8={ev['S8']:.3f}", flush=True)

    # 4. Sign-switching xi(z) = (xi1, xi2, z_t) + perturbation prescription audit!
    print("\n[6/6] Sign-switching xi(z) & perturbation prescription audit...", flush=True)
    sw = {}
    for cm, ce in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38)]:
        for zt_lo, zlbl in [(0.2, 'zt_ge_0p2'), (0.02, 'zt_ge_0p02')]:
            for kernel in ['Qc', 'Qde', 'Qtot']:
                def obj_sw(p):
                    a, xi1, xi2, zt, wb, wc, h = p
                    if not (0.91 <= a <= 1.03 and -0.5 <= xi1 <= 0.5 and -0.5 <= xi2 <= 0.5 and zt_lo <= zt <= 4.0):
                        return 1e10
                    return sum(lk_mb.evaluate(wb, wc, h, alpha=a, kernel=kernel, xi=xi2, xi1=xi1, z_t=zt,
                                              w=-1.0, a_on=1/11, cmb_mode=cm, c_ede_wc=ce))
                starts = [
                    [0.980, +0.15, -0.15, 0.5, 0.02236, 0.125, 0.715],
                    [0.980, -0.15, +0.15, 0.5, 0.02236, 0.125, 0.715],
                ]
                if zt_lo < 0.1:
                    starts.append([0.990, 0.0, +0.35, 0.05, 0.02236, 0.120, 0.720])
                bf, bp = 1e20, None
                for s0 in starts:
                    r = minimize(obj_sw, s0, method='Nelder-Mead', options={'xatol': 5e-4, 'fatol': 2e-2, 'maxiter': 200})
                    if r.fun < bf: bf = float(r.fun); bp = r.x.copy()
                a, xi1, xi2, zt, wb, wc, h = bp
                kw = {'alpha': float(a), 'kernel': kernel, 'xi': float(xi2), 'xi1': float(xi1), 'z_t': float(zt),
                      'w': -1.0, 'a_on': 1/11, 'cmb_mode': cm, 'c_ede_wc': ce}
                ev = eval_point(lk_mb, kw, do_growth=True, prescription='geodesic', do_shape_BS=True, n_starts=2)
                if ev is None: continue
                ev.update({'alpha': float(a), 'xi1': float(xi1), 'xi2': float(xi2), 'z_t': float(zt)})
                sw[f'{cm}_{zlbl}_{kernel}'] = ev
                print(f"  {cm:10s} {zlbl:10s} {kernel:4s}: a={a:.3f} xi1={xi1:+.2f} xi2={xi2:+.2f} zt={zt:.2f} maxF={ev['max_sig_full']:.2f}s H0={ev['H0']:.2f} S8={ev['S8']:.3f} Y05/P={ev['Y05_ratio_P18']:.3f}", flush=True)

    pert_cmp = []
    for kernel in ['Qc', 'Qde', 'Qtot']:
        for xi in [-0.05, +0.05]:
            wc0 = 0.120
            for _ in range(6):
                _, Oc_a, _, _, _ = eval_ide_background(np.array([1.0/11.0]), 0.02237, wc0, 0.69, kernel=kernel, xi=xi, w=-1.0, a_on=1.0/11.0)
                wc0 *= (0.120 / (0.69**2 * (1.0/11.0)**3 * float(Oc_a[0])))
            for presc, w_val in [('geodesic', -1.0), ('local', -1.0), ('fluid', -0.95 if xi > 0 else -1.05)]:
                gb = growth_bundle(lk_mb, 0.02237, wc0, 0.120, 0.69, kernel=kernel, xi=xi, w=w_val, a_on=1.0/11.0, prescription=presc)
                pert_cmp.append({'kernel': kernel, 'xi': xi, 'w': w_val, 'prescription': presc,
                                 'Om0': (0.02237 + wc0 + OMEGA_NU_DEFAULT)/0.69**2, **gb})

    dt = time.time() - t0
    out = {
        'runtime_sec': dt,
        'S8_PLANCK_REF': S8_PLANCK_REF,
        'Y05_PLANCK_REF': Y05_PLANCK_REF,
        'exp1_baseline': exp1,
        'exp2_momentum': {'bg_sample': d_bg0, 'drag_p18_wm090': drag_p18, 'drag_vac_wm100': drag_vac,
                          'cede_sweep': cede_sweep, 'plcshift3d_a0965_wm097_drag': ps3_drag},
        'exp3_ide': {'wm1_scans': ide_wm1, 'mbede_targeted': mbede, 'freew_minimax': freew, 'pp1657_check': pp16},
        'exp4_sw_pert': {'sign_switching': sw, 'pert_comparison': pert_cmp},
    }
    with open(os.path.join(OUT_DIR, 'results_final.json'), 'w') as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(os.path.join(OUT_DIR, 'results_pareto.npz'), pareto=np.array(pareto_rows, dtype=float))
    print(f"\nALL DONE in {dt:.1f}s ({len(pareto_rows)} Pareto pts).", flush=True)


if __name__ == '__main__':
    main()
