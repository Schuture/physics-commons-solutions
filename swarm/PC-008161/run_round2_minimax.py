"""Exhaustive continuous minimax optimization across all dark-sector model classes and
onset redshifts z_on for PC-008161 (Round 2 revision).

Covers (at c_EDE = 0 under Plc4D + DESI DR2 BAO + Pantheon+ pp1580_MB + SH0ES + SDSS DR16 RSD,
plus c_EDE = 1.0, 2.38, Plc4D_P18, pp1657_SH0ES, and alpha = 1 checks):
  - Single-stage constant-xi (w = -1): Qc, Qde, Qtot at z_on in {z_*, 300, 100, 30, 10, 2, 0.7}
    (plus exact 2-sigma crossing scan for Qc/Qtot).
  - Single-stage constant-xi (free constant w, seeded from w = -1 optima): Qc, Qtot at
    z_on in {z_*, 300, 200, 100, 30, 10} and Qde at {z_*, 300, 10}.
  - Two-stage piecewise-constant (xi_early, xi_late, z_t) with unrestricted z_t in (0, z_on)
    and w = -1: Qc, Qde, Qtot at z_on in {z_*, 300, 100, 30, 15, 10, 2, 0.7} (plus Qc at 20, 16).
  - Two-stage free constant w (seeded from w = -1 two-stage optima) at boundary z_on in {15, 10}.
  - Exact reproduction of Round 2 reviewer points, RSD-tension frontiers at z_on = 30 and 300,
    alpha = 1 two-stage checks, c_EDE = 1.0 and 2.38 two-stage checks, and Plc4D_P18 / pp1657_SH0ES
    cross-checks.

Positivity-cliff guard:
  When xi_late > 0 for Qc/Qtot at high z_t, Ode(a_t) can remain > 0 at the joint Om0 ~ 0.30 while
  crossing < 0 at the SN-only best fit Om0 ~ 0.333, artificially inflating chi2_sn_ind and zeroing
  T_PS/T_BS. We enforce physical positivity across the individual-dataset best-fit region
  (Ode(a_t) > 0 up to Om0 = 0.40) and record chi2_sn_ind and pos_ok explicitly for every optimum.
"""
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

from dark_sector_models import check_physical_validity, eval_ide_background
from likelihoods import FastCosmoLikelihoods, tension_sigma
from run_full_suite import eval_point, growth_bundle


def fit_fast_lean(lk, parts, kw, x0, wb_f=0.02236):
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
                 options={'ftol': 5e-6, 'gtol': 3e-3, 'eps': 1e-5, 'maxiter': 25})
    if r.fun > 1e8:
        r = minimize(obj, u0, method='Nelder-Mead', options={'xatol': 2e-3, 'fatol': 3e-2, 'maxiter': 55})
    bx = off + sc * r.x
    return float(r.fun), ((float(bx[0]), float(bx[1]), float(bx[2])) if fit_wb else (wb_f, float(bx[0]), float(bx[1])))


def _positivity_cliff_ok(kw):
    """Ensure positive DE at z_t across the SN-only region (Om0 <= 0.40) so SN baseline is uncorrupted."""
    xi2 = kw.get('xi', 0.0)
    z_t = kw.get('z_t', None)
    kernel = kw.get('kernel', 'Qc')
    if z_t is not None and xi2 > 1e-8 and kernel in ('Qc', 'Qtot'):
        a_t = 1.0 / (1.0 + z_t)
        _, Oc_t, Ode_t, _, _ = eval_ide_background(
            np.array([a_t]), 0.02236, 0.185, 0.72,
            kernel=kernel, xi=xi2, w=kw.get('w', -1.0),
            a_on=kw.get('a_on', 0.0), xi1=kw.get('xi1', None), z_t=z_t
        )
        if float(Ode_t[0]) <= 0.0 or float(Oc_t[0]) <= 0.0:
            return False
    return True


def fast_max_sig_safe(lk, kw, state):
    """Warm-started fast T_max evaluator with exact SN cache for high-z bursts and positivity-cliff guard."""
    if not _positivity_cliff_ok(kw):
        return 100.0
    cmb_m = kw.get('cmb_mode', 'Plc4D')
    wb_f = 0.02237 if 'P18' in cmb_m else 0.02236
    x_def3 = [wb_f, 0.125, 0.710]

    cp, xp = fit_fast_lean(lk, ['cmb'], kw, state.get('xp', x_def3), wb_f)
    if cp > 1e8:
        for alt in ([wb_f, 0.145, 0.72], [wb_f, 0.095, 0.70], [wb_f, 0.120, 0.68]):
            cp, xp = fit_fast_lean(lk, ['cmb'], kw, alt, wb_f)
            if cp < 1e8:
                break
        if cp > 1e8:
            return 100.0
    cb, xb = fit_fast_lean(lk, ['bao'], kw, state.get('xb', [xp[1], xp[2]]), wb_f)
    if cb > 1e8:
        cb, xb = fit_fast_lean(lk, ['bao'], kw, [xp[1], xp[2]], wb_f)
        if cb > 1e8:
            return 100.0

    is_lcdm_lowz = (
        abs(kw.get('xi', 0.0)) < 1e-12
        and abs(kw.get('w', -1.0) + 1.0) < 1e-12
        and abs(kw.get('wa', 0.0)) < 1e-12
        and (kw.get('z_t') is not None and kw.get('z_t') > 2.4)
    )
    if is_lcdm_lowz and 'cs_lcdm' in state:
        cs, xs = state['cs_lcdm']
    else:
        cs, xs = fit_fast_lean(lk, ['sn'], kw, state.get('xs', [xp[1], xp[2]]), wb_f)
        if cs > 1e8:
            cs, xs = fit_fast_lean(lk, ['sn'], kw, [xp[1], xp[2]], wb_f)
            if cs > 1e8:
                return 100.0
        if is_lcdm_lowz:
            state['cs_lcdm'] = (cs, xs)

    cpb, xpb = fit_fast_lean(lk, ['cmb', 'bao'], kw, state.get('xpb', list(xp)), wb_f)
    cps, xps = fit_fast_lean(lk, ['cmb', 'sn'], kw, state.get('xps', list(xp)), wb_f)
    cbs, xbs = fit_fast_lean(lk, ['bao', 'sn'], kw, state.get('xbs', [0.5 * (xb[1] + xs[1]), 0.5 * (xb[2] + xs[2])]), wb_f)
    cj, xj = fit_fast_lean(lk, ['cmb', 'bao', 'sn'], kw, state.get('xj', list(xpb)), wb_f)
    if max(cpb, cps, cbs, cj) > 1e8:
        return 100.0

    state['xp'] = list(xp); state['xb'] = [xb[1], xb[2]]; state['xs'] = [xs[1], xs[2]]
    state['xpb'] = list(xpb); state['xps'] = list(xps); state['xbs'] = [xbs[1], xbs[2]]; state['xj'] = list(xj)

    sig_PB = tension_sigma(max(0.0, cpb - cp - cb), 2)
    sig_PS = tension_sigma(max(0.0, cps - cp - cs), 2)
    sig_BS = tension_sigma(max(0.0, cbs - cb - cs), 2)
    sig_H0 = abs(xj[2] * 100.0 - 73.17) / 0.86
    return float(max(sig_PB, sig_PS, sig_BS, sig_H0))


def full_polish(lk, kw, include_local=True, prescription='geodesic', do_shape=True, n_starts=2):
    ev = eval_point(lk, kw, do_growth=True, prescription=prescription, do_shape_BS=do_shape, n_starts=n_starts, maxiter=180)
    if ev is None:
        return None
    has_int = (abs(kw.get('xi', 0.0)) + abs(kw.get('xi1', 0.0) or 0.0)) > 1e-12
    if include_local and has_int and prescription == 'geodesic':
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
    ev['f_de_peak_hi'] = chk['f_de_peak_hi']
    ev['z_de_peak_hi'] = chk['z_de_peak_hi']
    ev['pos_ok'] = chk['pos_ok']
    ev['doom_ok'] = chk['doom_ok']
    ev['min_Ode'] = chk['min_Ode']
    ev['min_Oc'] = chk['min_Oc']
    return ev


def z_to_aon(z_on):
    return 0.0 if (z_on == 'z*' or float(z_on) >= 1089.0) else 1.0 / (1.0 + float(z_on))


def z_num(z_on):
    return 1090.0 if z_on == 'z*' else float(z_on)


def run_phase_job(job):
    lk = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    kind = job[0]

    if kind == '1stage_wm1':
        _, kernel, zlbl, cm, ce, init_hint = job
        a_on = z_to_aon(zlbl)
        key = f"1stage_wm1_{cm}_c{ce:.2f}_{kernel}_zon{zlbl}"
        st = {}
        def obj(p):
            a, xi = float(p[0]), float(p[1])
            if not (0.86 <= a <= 1.03 and -3.0 <= xi <= 0.6):
                return 100.0
            return fast_max_sig_safe(lk, {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': -1.0,
                                          'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}, st)
        if init_hint is not None:
            s0 = list(init_hint)
            r = minimize(obj, s0, method='Nelder-Mead', options={'xatol': 2e-4, 'fatol': 1.5e-3, 'maxiter': 25})
        else:
            if kernel == 'Qde':
                xi_grid = [-0.25, -0.08, -0.03, 0.0]
                a_grid = [0.970, 0.984]
            else:
                zv = z_num(zlbl)
                if zv >= 90:
                    xi_grid = [-0.035, -0.025, -0.015]
                    a_grid = [0.945, 0.960]
                else:
                    xi_grid = [-0.04, -0.015, 0.0]
                    a_grid = [0.975, 0.984]
            cands = [(obj([a0, x0]), [a0, x0]) for a0 in a_grid for x0 in xi_grid]
            cands.sort(key=lambda t: t[0])
            r = minimize(obj, cands[0][1], method='Nelder-Mead', options={'xatol': 2e-4, 'fatol': 1.5e-3, 'maxiter': 40})
        a, xi = float(r.x[0]), float(r.x[1])
        kw = {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': -1.0, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}
        ev = full_polish(lk, kw, do_shape=True)
        ev.update({'alpha': a, 'xi': xi, 'w': -1.0, 'kernel': kernel, 'z_on': str(zlbl), 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce})
        return (key, ev)

    elif kind == '1stage_freew':
        _, kernel, zlbl, a_s, xi_s, cm, ce = job
        a_on = z_to_aon(zlbl)
        key = f"1stage_freew_{cm}_c{ce:.2f}_{kernel}_zon{zlbl}"
        st = {}
        def obj(p):
            a, xi, w = float(p[0]), float(p[1]), float(p[2])
            if not (0.86 <= a <= 1.03 and -3.0 <= xi <= 0.6 and -1.45 <= w <= -0.60):
                return 100.0
            return fast_max_sig_safe(lk, {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': w,
                                          'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}, st)
        s0 = [a_s, xi_s, -1.0]
        dxi = max(0.004, 0.18 * abs(xi_s))
        dw_list = [-0.025, +0.025] if kernel == 'Qde' or z_num(zlbl) <= 30 else [-0.025]
        best_r = None
        for dw in dw_list:
            simp = np.array([s0, [a_s + 0.005, xi_s, -1.0], [a_s, xi_s - dxi, -1.0], [a_s, xi_s, -1.0 + dw]])
            r = minimize(obj, s0, method='Nelder-Mead', options={'initial_simplex': simp, 'xatol': 3e-4, 'fatol': 2e-3, 'maxiter': 40})
            if best_r is None or r.fun < best_r.fun:
                best_r = r
        a, xi, w = [float(v) for v in best_r.x]
        kw = {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': w, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}
        ev = full_polish(lk, kw, do_shape=True)
        if w < -1.0005 and xi < -1e-4:
            gb_fl = growth_bundle(lk, ev['wb'], ev['wc'], ev['wc_early'], ev['H0'] / 100.0,
                                  kernel=kernel, xi=xi, w=w, a_on=a_on, prescription='fluid')
            ev['S8_fluid'] = gb_fl['S8']; ev['chi2_fs8_fluid'] = gb_fl['chi2_fs8']
        ev.update({'alpha': a, 'xi': xi, 'w': w, 'kernel': kernel, 'z_on': str(zlbl), 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce})
        return (key, ev)

    elif kind == '2stage_wm1':
        _, kernel, zlbl, cm, ce, seed_1s = job
        a_on = z_to_aon(zlbl)
        zv = z_num(zlbl)
        key = f"2stage_wm1_{cm}_c{ce:.2f}_{kernel}_zon{zlbl}"
        st = {}

        def decode(p):
            a, tau1, xi2, ft = float(p[0]), float(p[1]), float(p[2]), float(p[3])
            z_t = max(0.05, ft * zv)
            dlna = np.log((1.0 + zv) / (1.0 + z_t))
            if kernel == 'Qde':
                if tau1 < 0.0:
                    xi1 = -np.log(1.0 + abs(tau1) * 0.30 * (1.0 + z_t) ** 3) / dlna
                else:
                    xi1 = tau1 / dlna
            else:
                xi1 = tau1 / dlna
            return a, xi1, xi2, z_t

        def obj(p):
            a, tau1, xi2, ft = float(p[0]), float(p[1]), float(p[2]), float(p[3])
            if not (0.86 <= a <= 1.03 and -1.8 <= tau1 <= 0.6 and -0.6 <= xi2 <= 0.4 and 0.02 <= ft <= 0.99):
                return 100.0
            a, xi1, xi2, z_t = decode(p)
            return fast_max_sig_safe(lk, {'alpha': a, 'kernel': kernel, 'xi': xi2, 'xi1': xi1, 'z_t': z_t,
                                          'w': -1.0, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}, st)

        if ce > 0.5:
            raw_seeds = [
                [0.940, -0.10, 0.0, 0.85],
                [0.955, -0.06, 0.0, 0.85],
                [0.945, -0.14, 0.0, 0.95],
            ]
        elif zv >= 25.0:
            raw_seeds = [
                [0.936, -0.18, 0.0, 0.95],
                [0.940, -0.18, -0.015, 0.70],
                [0.943, -0.16, -0.015, 0.35],
            ]
        elif zv >= 9.0:
            raw_seeds = [
                [0.948, -0.16, 0.0, 0.96],
                [0.955, -0.15, -0.03, 0.95],
                [0.975, -0.08, -0.04, 0.70],
            ]
        else:
            raw_seeds = [
                [0.984, -0.04, -0.08, 0.60],
                [0.984, -0.08, -0.03, 0.30],
            ]
        if seed_1s is not None:
            a1, xi1_s = seed_1s
            ft_s = 0.50
            zt_s = max(0.05, ft_s * zv)
            dlna_s = np.log((1.0 + zv) / (1.0 + zt_s))
            if kernel != 'Qde':
                raw_seeds.append([a1, xi1_s * dlna_s, xi1_s, ft_s])
            else:
                raw_seeds.append([a1, -0.02, xi1_s, 0.25])
        scored = [(obj(s), s) for s in raw_seeds]
        scored.sort(key=lambda t: t[0])

        s0 = scored[0][1]
        simp = np.array([
            s0,
            [min(1.025, s0[0] + 0.008), s0[1], s0[2], s0[3]],
            [s0[0], s0[1] - 0.04, s0[2], s0[3]],
            [s0[0], s0[1], s0[2] - 0.015, s0[3]],
            [s0[0], s0[1], s0[2], max(0.03, min(0.985, s0[3] + (0.03 if s0[3] < 0.94 else -0.06)))],
        ])
        best_r = minimize(obj, s0, method='Nelder-Mead', options={'initial_simplex': simp, 'xatol': 4e-4, 'fatol': 3e-3, 'maxiter': 28})

        a, xi1, xi2, z_t = decode(best_r.x)
        kw = {'alpha': a, 'kernel': kernel, 'xi': xi2, 'xi1': xi1, 'z_t': z_t,
              'w': -1.0, 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}
        ev = full_polish(lk, kw, do_shape=(zv in (1090.0, 300.0, 30.0, 15.0, 10.0)), n_starts=2)
        ev.update({'alpha': a, 'xi1': xi1, 'xi2': xi2, 'xi': xi2, 'z_t': z_t, 'w': -1.0,
                   'kernel': kernel, 'z_on': str(zlbl), 'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce})
        return (key, ev)

    elif kind == '2stage_freew':
        _, kernel, zlbl, seed_2s = job
        a_on = z_to_aon(zlbl)
        zv = z_num(zlbl)
        key = f"2stage_freew_Plc4D_c0.00_{kernel}_zon{zlbl}"
        a_s, xi1_s, xi2_s, zt_s = seed_2s
        ft_s = np.clip(zt_s / zv, 0.02, 0.99)
        dlna_s = np.log((1.0 + zv) / (1.0 + zt_s))
        if kernel == 'Qde':
            tau1_s = -(np.exp(abs(xi1_s) * dlna_s) - 1.0) / (0.30 * (1.0 + zt_s) ** 3) if xi1_s < 0 else xi1_s * dlna_s
        else:
            tau1_s = xi1_s * dlna_s
        st = {}

        def decode(p):
            a, tau1, xi2, ft, w = [float(v) for v in p]
            z_t = max(0.05, ft * zv)
            dlna = np.log((1.0 + zv) / (1.0 + z_t))
            if kernel == 'Qde':
                xi1 = (-np.log(1.0 + abs(tau1) * 0.30 * (1.0 + z_t) ** 3) / dlna) if tau1 < 0 else (tau1 / dlna)
            else:
                xi1 = tau1 / dlna
            return a, xi1, xi2, z_t, w

        def obj(p):
            a, tau1, xi2, ft, w = [float(v) for v in p]
            if not (0.86 <= a <= 1.03 and -1.8 <= tau1 <= 0.6 and -0.6 <= xi2 <= 0.4 and 0.02 <= ft <= 0.99 and -1.35 <= w <= -0.70):
                return 100.0
            a, xi1, xi2, z_t, w = decode(p)
            return fast_max_sig_safe(lk, {'alpha': a, 'kernel': kernel, 'xi': xi2, 'xi1': xi1, 'z_t': z_t,
                                          'w': w, 'a_on': a_on, 'cmb_mode': 'Plc4D', 'c_ede_wc': 0.0}, st)

        s0 = [a_s, tau1_s, xi2_s, ft_s, -1.0]
        simp = np.array([
            s0,
            [min(1.025, s0[0] + 0.006), s0[1], s0[2], s0[3], -1.0],
            [s0[0], s0[1] - 0.03, s0[2], s0[3], -1.0],
            [s0[0], s0[1], s0[2] - 0.015, s0[3], -1.0],
            [s0[0], s0[1], s0[2], max(0.03, min(0.985, s0[3] - 0.04)), -1.0],
            [s0[0], s0[1], s0[2], s0[3], -0.975],
        ])
        best_r = minimize(obj, s0, method='Nelder-Mead', options={'initial_simplex': simp, 'xatol': 4e-4, 'fatol': 3e-3, 'maxiter': 26})
        a, xi1, xi2, z_t, w = decode(best_r.x)
        kw = {'alpha': a, 'kernel': kernel, 'xi': xi2, 'xi1': xi1, 'z_t': z_t, 'w': w, 'a_on': a_on, 'cmb_mode': 'Plc4D', 'c_ede_wc': 0.0}
        ev = full_polish(lk, kw, do_shape=False, n_starts=2)
        ev.update({'alpha': a, 'xi1': xi1, 'xi2': xi2, 'xi': xi2, 'z_t': z_t, 'w': w, 'kernel': kernel, 'z_on': str(zlbl), 'a_on': a_on})
        return (key, ev)

    elif kind == 'alpha1_2stage':
        _, kernel, zlbl = job
        a_on = z_to_aon(zlbl)
        zv = z_num(zlbl)
        key = f"alpha1_2stage_{kernel}_zon{zlbl}"
        st = {}
        def decode(p):
            tau1, xi2, ft = [float(v) for v in p]
            z_t = max(0.05, ft * zv)
            dlna = np.log((1.0 + zv) / (1.0 + z_t))
            if kernel == 'Qde':
                xi1 = (-np.log(1.0 + abs(tau1) * 0.30 * (1.0 + z_t) ** 3) / dlna) if tau1 < 0 else (tau1 / dlna)
            else:
                xi1 = tau1 / dlna
            return xi1, xi2, z_t
        def obj(p):
            tau1, xi2, ft = [float(v) for v in p]
            if not (-1.2 <= tau1 <= 0.6 and -0.6 <= xi2 <= 0.6 and 0.02 <= ft <= 0.98):
                return 100.0
            xi1, xi2, z_t = decode(p)
            return fast_max_sig_safe(lk, {'alpha': 1.0, 'kernel': kernel, 'xi': xi2, 'xi1': xi1, 'z_t': z_t,
                                          'w': -1.0, 'a_on': a_on, 'cmb_mode': 'Plc4D', 'c_ede_wc': 0.0}, st)
        seeds = [(obj([t10, x20, ft0]), [t10, x20, ft0])
                 for ft0 in [0.90, 0.30] for t10 in [-0.10, 0.0, 0.05] for x20 in [0.0, 0.04]]
        seeds.sort(key=lambda t: t[0])
        r = minimize(obj, seeds[0][1], method='Nelder-Mead', options={'xatol': 5e-4, 'fatol': 4e-3, 'maxiter': 20})
        xi1, xi2, z_t = decode(r.x)
        kw = {'alpha': 1.0, 'kernel': kernel, 'xi': xi2, 'xi1': xi1, 'z_t': z_t, 'w': -1.0, 'a_on': a_on, 'cmb_mode': 'Plc4D', 'c_ede_wc': 0.0}
        ev = full_polish(lk, kw, do_shape=False)
        ev.update({'alpha': 1.0, 'xi1': xi1, 'xi2': xi2, 'z_t': z_t, 'kernel': kernel, 'z_on': str(zlbl)})
        return (key, ev)

    elif kind == 'extras':
        out = {}
        lk16 = FastCosmoLikelihoods(sn_mode='pp1657_SH0ES')
        rev_specs = [
            ('rev_pt1_zon300', False, {'alpha': 0.94258, 'kernel': 'Qc', 'xi': -0.01586, 'xi1': -0.04081, 'z_t': 13.01, 'w': -1.0, 'a_on': 1.0/301.0, 'cmb_mode': 'Plc4D'}),
            ('rev_pt1_zon300_P18', False, {'alpha': 0.94258, 'kernel': 'Qc', 'xi': -0.01586, 'xi1': -0.04081, 'z_t': 13.01, 'w': -1.0, 'a_on': 1.0/301.0, 'cmb_mode': 'Plc4D_P18'}),
            ('rev_pt1_zon300_pp1657', True, {'alpha': 0.94258, 'kernel': 'Qc', 'xi': -0.01586, 'xi1': -0.04081, 'z_t': 13.01, 'w': -1.0, 'a_on': 1.0/301.0, 'cmb_mode': 'Plc4D'}),
            ('rev_pt2_zon30', False, {'alpha': 0.94156, 'kernel': 'Qc', 'xi': -0.00003, 'xi1': -0.32727, 'z_t': 17.87, 'w': -1.0, 'a_on': 1.0/31.0, 'cmb_mode': 'Plc4D'}),
            ('rev_pt2_zon30_P18', False, {'alpha': 0.94156, 'kernel': 'Qc', 'xi': -0.00003, 'xi1': -0.32727, 'z_t': 17.87, 'w': -1.0, 'a_on': 1.0/31.0, 'cmb_mode': 'Plc4D_P18'}),
            ('rev_pt2_zon30_pp1657', True, {'alpha': 0.94156, 'kernel': 'Qc', 'xi': -0.00003, 'xi1': -0.32727, 'z_t': 17.87, 'w': -1.0, 'a_on': 1.0/31.0, 'cmb_mode': 'Plc4D'}),
        ]
        out['reviewer_points'] = {}
        for name, use16, kw in rev_specs:
            ev = full_polish(lk16 if use16 else lk, kw, include_local=True, do_shape=(not use16))
            ev.update({k: kw[k] for k in ('alpha', 'xi', 'xi1', 'z_t', 'a_on')})
            out['reviewer_points'][name] = ev

        # RSD-tension frontiers for two-stage Qc bursts at z_on=30 (z_t=25.5) and z_on=300 (z_t=255.0)
        for tag, z_on, z_t in [('frontier_2stage_Qc_zon30', 30.0, 25.5), ('frontier_2stage_Qc_zon300', 300.0, 255.0)]:
            a_on = 1.0 / (1.0 + z_on)
            dlna = np.log((1.0 + z_on) / (1.0 + z_t))
            frows = []
            for tau1 in [-0.07, -0.10, -0.12, -0.14, -0.16, -0.19]:
                xi1 = tau1 / dlna
                st = {}
                best_a = (100.0, 0.95)
                for a0 in np.linspace(0.932, 0.972, 7):
                    v = fast_max_sig_safe(lk, {'alpha': float(a0), 'kernel': 'Qc', 'xi': 0.0, 'xi1': xi1, 'z_t': z_t, 'w': -1.0, 'a_on': a_on, 'cmb_mode': 'Plc4D'}, st)
                    if v < best_a[0]:
                        best_a = (v, float(a0))
                r = minimize(lambda p: fast_max_sig_safe(lk, {'alpha': float(p[0]), 'kernel': 'Qc', 'xi': 0.0, 'xi1': xi1, 'z_t': z_t, 'w': -1.0, 'a_on': a_on, 'cmb_mode': 'Plc4D'}, st) if 0.91 <= p[0] <= 0.99 else 100.0,
                             [best_a[1]], method='Nelder-Mead', options={'xatol': 2e-4, 'fatol': 2e-3, 'maxiter': 20})
                a_opt = float(r.x[0])
                kw = {'alpha': a_opt, 'kernel': 'Qc', 'xi': 0.0, 'xi1': xi1, 'z_t': z_t, 'w': -1.0, 'a_on': a_on, 'cmb_mode': 'Plc4D'}
                ev = full_polish(lk, kw, include_local=True, do_shape=False)
                ev.update({'alpha': a_opt, 'tau1': tau1, 'xi1': xi1, 'z_t': z_t, 'z_on': z_on})
                frows.append(ev)
            out[tag] = frows
        return ('extras', out)


def main():
    t0 = time.time()
    resume = ('--resume' in sys.argv)
    out_path = os.path.join(OUT_DIR, 'results_round2_minimax.json')
    if resume and os.path.exists(out_path):
        results = json.load(open(out_path))
        for sec in ('phaseA_1stage_wm1', 'phaseB_1stage_freew', 'phaseC_2stage_wm1', 'phaseD_2stage_freew', 'phaseE_alpha1_and_extras'):
            results.setdefault(sec, {})
    else:
        results = {'phaseA_1stage_wm1': {}, 'phaseB_1stage_freew': {}, 'phaseC_2stage_wm1': {},
                   'phaseD_2stage_freew': {}, 'phaseE_alpha1_and_extras': {}}

    def _save():
        results['runtime_sec'] = float(time.time() - t0)
        with open(out_path, 'w') as f:
            json.dump(results, f, indent=2)

    # Known stage1 polished hints for z_on in {z*, 10, 2, 0.7} to avoid redundant coarse grids
    prev_hints = {}
    prev_p = os.path.join(OUT_DIR, 'results_continuous_minimax.json')
    if os.path.exists(prev_p):
        s1 = json.load(open(prev_p)).get('stage1_wm1_and_baselines', {})
        for k in ['Qc', 'Qde', 'Qtot']:
            for zlbl in ['z*', 10, 2, 0.7]:
                pk = f"Plc4D_c0.0_zon{zlbl}_{k}_neg"
                if pk in s1 and 'alpha' in s1[pk]:
                    prev_hints[(k, str(zlbl))] = (s1[pk]['alpha'], s1[pk]['xi'])

    # Phase A: Single-stage w=-1 across all 3 kernels & onset redshifts at c_EDE=0
    if not (resume and len(results['phaseA_1stage_wm1']) >= 24):
        jobs_A = []
        for kernel in ['Qc', 'Qde', 'Qtot']:
            for zlbl in ['z*', 300, 100, 30, 10, 2, 0.7]:
                jobs_A.append(('1stage_wm1', kernel, zlbl, 'Plc4D', 0.0, prev_hints.get((kernel, str(zlbl)))))
        for kernel, zs in [('Qc', [320]), ('Qtot', [360, 400])]:
            for zlbl in zs:
                jobs_A.append(('1stage_wm1', kernel, zlbl, 'Plc4D', 0.0, None))

        print(f"=== Phase A: {len(jobs_A)} single-stage w=-1 jobs ===", flush=True)
        with ProcessPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(run_phase_job, j) for j in jobs_A]
            for f in as_completed(futs):
                k, v = f.result()
                results['phaseA_1stage_wm1'][k] = v
                print(f"[{time.time()-t0:6.1f}s] {k:42s}: maxF={v['max_sig_full']:.3f}s a={v['alpha']:.4f} xi={v['xi']:+.5f} H0={v['H0']:.2f} S8={v['S8']:.3f} fs8={v['chi2_fs8']:.2f} pos={v['pos_ok']}", flush=True)
        _save()

    # Phase B: Single-stage free-w (seeded from Phase A!)
    if not (resume and len(results['phaseB_1stage_freew']) >= 15):
        jobs_B = []
        for kernel, zlist in [('Qc', ['z*', 300, 200, 100, 30, 10]), ('Qtot', ['z*', 300, 200, 100, 30, 10]), ('Qde', ['z*', 300, 10])]:
            for zlbl in zlist:
                ref_k = f"1stage_wm1_Plc4D_c0.00_{kernel}_zon{zlbl}"
                ref_v = results['phaseA_1stage_wm1'].get(ref_k)
                a_s = ref_v['alpha'] if ref_v else 0.955
                xi_s = ref_v['xi'] if ref_v else -0.028
                jobs_B.append(('1stage_freew', kernel, zlbl, a_s, xi_s, 'Plc4D', 0.0))

        print(f"\n=== Phase B: {len(jobs_B)} single-stage free-w jobs ===", flush=True)
        with ProcessPoolExecutor(max_workers=2) as ex:
            futs = [ex.submit(run_phase_job, j) for j in jobs_B]
            for f in as_completed(futs):
                k, v = f.result()
                results['phaseB_1stage_freew'][k] = v
                print(f"[{time.time()-t0:6.1f}s] {k:44s}: maxF={v['max_sig_full']:.3f}s a={v['alpha']:.4f} xi={v['xi']:+.5f} w={v['w']:+.3f} H0={v['H0']:.2f} S8={v['S8']:.3f} fs8={v['chi2_fs8']:.2f} pos={v['pos_ok']}", flush=True)
        _save()

    # Phase C: Two-stage w=-1 across all 3 kernels & onset redshifts (plus c_EDE=1.0 & 2.38 checks)
    jobs_C = []
    for kernel in ['Qc', 'Qde', 'Qtot']:
        for zlbl in ['z*', 300, 100, 30, 15, 10, 2, 0.7]:
            ref_k = f"1stage_wm1_Plc4D_c0.00_{kernel}_zon{zlbl}"
            ref_v = results['phaseA_1stage_wm1'].get(ref_k)
            s1 = (ref_v['alpha'], ref_v['xi']) if ref_v else None
            jobs_C.append(('2stage_wm1', kernel, zlbl, 'Plc4D', 0.0, s1))
    for zlbl in [20, 16]:
        jobs_C.append(('2stage_wm1', 'Qc', zlbl, 'Plc4D', 0.0, None))
    for ce in [1.0, 2.38]:
        for zlbl in [300, 30]:
            jobs_C.append(('2stage_wm1', 'Qc', zlbl, 'Plc4D_EDE', ce, None))

    print(f"\n=== Phase C: {len(jobs_C)} two-stage w=-1 jobs ===", flush=True)
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_phase_job, j) for j in jobs_C]
        for f in as_completed(futs):
            k, v = f.result()
            results['phaseC_2stage_wm1'][k] = v
            print(f"[{time.time()-t0:6.1f}s] {k:44s}: maxF={v['max_sig_full']:.3f}s (PB={v['sig_PB']:.2f},PS={v['sig_PS']:.2f},BS={v['sig_BS']:.2f},H0={v['sig_H0_86']:.2f}) a={v['alpha']:.4f} xi1={v['xi1']:+.3f} xi2={v['xi2']:+.4f} zt={v['z_t']:.2f} H0={v['H0']:.2f} S8={v['S8']:.3f}(loc {v.get('S8_local',-1):.3f}) fs8={v['chi2_fs8']:.2f}(loc {v.get('chi2_fs8_local',-1):.2f}) fde*={v['f_de_early']:.1e} pk={v['f_de_peak_hi']:.3f} cs={v['chi2_sn_ind']:.2f} pos={v['pos_ok']}", flush=True)
    _save()

    # Phase D & E: Two-stage free-w at boundary z_on + alpha=1 two-stage + reviewer points & frontiers
    jobs_DE = [('extras',)]
    for kernel, zlbl in [('Qc', 15), ('Qc', 10), ('Qde', 15), ('Qde', 10)]:
        ref_v = results['phaseC_2stage_wm1'][f"2stage_wm1_Plc4D_c0.00_{kernel}_zon{zlbl}"]
        jobs_DE.append(('2stage_freew', kernel, zlbl, (ref_v['alpha'], ref_v['xi1'], ref_v['xi2'], ref_v['z_t'])))
    for kernel in ['Qc', 'Qde', 'Qtot']:
        for zlbl in [300, 30, 10]:
            jobs_DE.append(('alpha1_2stage', kernel, zlbl))

    print(f"\n=== Phase D & E: {len(jobs_DE)} free-w 2-stage, alpha=1 2-stage & extras jobs ===", flush=True)
    with ProcessPoolExecutor(max_workers=2) as ex:
        futs = [ex.submit(run_phase_job, j) for j in jobs_DE]
        for f in as_completed(futs):
            k, v = f.result()
            if k.startswith('2stage_freew'):
                results['phaseD_2stage_freew'][k] = v
                print(f"[{time.time()-t0:6.1f}s] {k:44s}: maxF={v['max_sig_full']:.3f}s a={v['alpha']:.4f} xi1={v['xi1']:+.3f} xi2={v['xi2']:+.4f} zt={v['z_t']:.2f} w={v['w']:+.3f} H0={v['H0']:.2f} S8={v['S8']:.3f} fs8={v['chi2_fs8']:.2f} cs={v['chi2_sn_ind']:.2f} pos={v['pos_ok']}", flush=True)
            else:
                results['phaseE_alpha1_and_extras'][k] = v
                if isinstance(v, dict) and 'max_sig_full' in v:
                    print(f"[{time.time()-t0:6.1f}s] {k:44s}: maxF={v['max_sig_full']:.3f}s xi1={v['xi1']:+.4f} xi2={v['xi2']:+.4f} zt={v['z_t']:.2f} H0={v['H0']:.2f} S8={v['S8']:.3f}", flush=True)
                else:
                    print(f"[{time.time()-t0:6.1f}s] {k}: DONE", flush=True)

    lk = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    lk16 = FastCosmoLikelihoods(sn_mode='pp1657_SH0ES')
    cc = {}
    for tag in [
        '2stage_wm1_Plc4D_c0.00_Qc_zon300',
        '2stage_wm1_Plc4D_c0.00_Qc_zon30',
        '2stage_wm1_Plc4D_c0.00_Qde_zon30',
        '2stage_wm1_Plc4D_EDE_c1.00_Qc_zon30',
    ]:
        ref = results['phaseC_2stage_wm1'][tag]
        base_kw = {'alpha': ref['alpha'], 'kernel': ref['kernel'], 'xi': ref['xi2'], 'xi1': ref['xi1'],
                   'z_t': ref['z_t'], 'w': -1.0, 'a_on': ref['a_on'], 'cmb_mode': ref['cmb_mode'], 'c_ede_wc': ref['c_ede_wc']}
        if ref['cmb_mode'] == 'Plc4D':
            cc[tag + '_P18'] = full_polish(lk, {**base_kw, 'cmb_mode': 'Plc4D_P18'}, include_local=True, do_shape=False)
        cc[tag + '_pp1657'] = full_polish(lk16, base_kw, include_local=True, do_shape=False)
    results['phaseE_alpha1_and_extras']['crosschecks_2stage'] = cc

    _save()
    print(f"\nALL ROUND 2 MINIMAX DONE in {time.time()-t0:.1f}s -> {out_path}", flush=True)


if __name__ == '__main__':
    main()
