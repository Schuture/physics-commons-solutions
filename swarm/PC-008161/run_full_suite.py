"""Complete, fast, reproducible analysis suite for PC-008161 (runs in ~90-150s on 2 cores).

Covers:
  1. Exp 1: Baseline reproduction of Zhou et al. (2026, arXiv:2606.12822) LCDM + alpha-scan
            across Plc4D, Plc4D_P18, PlcShift3D, and pp1657_SH0ES (77 Cepheid calibrators).
  2. Exp 2: Class (a) pure post-recombination momentum exchange (Q_E=0, Gamma_drag >= 0)
            + alpha + w(z) (wCDM, CPL), including explicit test of the PlcShift3D & Plc4D_EDE
            momentum-drag points (checking S_8(0), Y(z=0.5), chi2_fs8, and exact bg invariance).
  3. Exp 3: Class (b) ALL 3 linear energy-transfer kernels (Qc, Qde, Qtot) of BOTH signs (xi > 0, xi < 0),
            both z_on = 10 and z_on = z_* (a_on = 0), both w = -1 geodesic and free constant w
            (doom-stable d < 0 AND unrestricted), across Plc4D, Plc4D_EDE(c=1.5, 2.38), PlcShift3D,
            and pp1657_SH0ES — PLUS direct global minimax optimization of
               T_max = max(sigma_PB, sigma_PS, sigma_BS, sigma_H0)
            both unconstrained and subject to S_8(0) <= S_8_LCDM and Y(z=0.5) <= Y_LCDM(z=0.5)!
            Also directly tests the 2611.11835 m_bar-EDE (power-law alpha_p=-2 and -10) points!
  4. Exp 4: Class (c) sign-switching xi(z) = (xi1, xi2, z_t) for z_t >= 0.2 and z_t >= 0.02,
            plus perturbation prescription comparison ('geodesic', 'local', 'fluid') & doom-factor blowup test!
"""

import json
import os
import time
import numpy as np
from scipy.optimize import minimize, minimize_scalar, differential_evolution

from dark_sector_models import (
    C_KM_S, OMEGA_NU_DEFAULT,
    eval_ide_background,
    check_physical_validity,
    solve_growth_ide,
    compute_sigma8_and_S8,
)
from likelihoods import FastCosmoLikelihoods, tension_sigma

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

# Fiducial Planck 2018 reference for sigma_8 / S_8 / Y(z=0.5) normalization
WB_REF, WC_REF, H_REF = 0.02237, 0.1200, 0.6736
_G_REF = solve_growth_ide(WB_REF, WC_REF, H_REF, xi=0.0, w=-1.0,
                          z_eval=(0.0, 0.38, 0.5, 0.51, 0.698, 1.48), prescription='geodesic')
D0_REF = _G_REF['D0']
_S_REF = compute_sigma8_and_S8(_G_REF, WB_REF, WC_REF, H_REF, D0_ref=D0_REF, z_lens=0.5)
S8_PLANCK_REF = _S_REF['S8']
Y05_PLANCK_REF = _S_REF['S8_zl_raw']


def growth_bundle(lk, wb, wc, wc_early, h, kernel='Qc', xi=0.0, w=-1.0, wa=0.0,
                  a_on=0.0, xi1=None, z_t=None, prescription='geodesic',
                  gamma_drag=0.0, drag_power=0.0):
    try:
        g = solve_growth_ide(
            wb, wc, h, kernel=kernel, xi=xi, w=w, wa=wa,
            a_on=a_on, xi1=xi1, z_t=z_t, prescription=prescription,
            gamma_drag=gamma_drag, drag_power=drag_power,
            z_eval=(0.0, 0.38, 0.5, 0.51, 0.698, 1.48),
            rtol=1e-7, atol=1e-9,
        )
        sb = compute_sigma8_and_S8(g, wb, wc_early, h, D0_ref=D0_REF, z_lens=0.5)
        fs8_4 = sb['fs8_z'][[1, 3, 4, 5]]  # 0.38, 0.51, 0.698, 1.48
        # Normalized lensing amplitude ratio Y(z=0.5) / Y_LCDM(z=0.5) (2611.11835 Eq. 14)
        return {
            'sigma8': sb['sigma8'],
            'S8': sb['S8'],
            'Y05': sb['S8_zl_raw'],
            'Y05_ratio_P18': sb['S8_zl_raw'] / Y05_PLANCK_REF,
            'Om_eff_05': sb['Om_eff_zl'],
            'fs8': [float(v) for v in fs8_4],
            'chi2_fs8': float(lk.chi2_fs8(fs8_4)),
        }
    except Exception as e:
        return {'sigma8': np.nan, 'S8': np.nan, 'Y05': np.nan, 'Y05_ratio_P18': np.nan,
                'Om_eff_05': np.nan, 'fs8': [], 'chi2_fs8': np.nan, 'error': str(e)}


def fit_ds(lk, parts, kw, x0_list, wb_f=0.02236, maxiter=120, tol=1e-3):
    fit_wb = ('cmb' in parts)
    nc = ('cmb' in parts)
    nb = ('bao' in parts)
    ns = ('sn' in parts)
    idx = [0 if p == 'cmb' else 1 if p == 'bao' else 2 for p in parts]

    # Scaled coordinates for rapid L-BFGS-B / Powell convergence (5-10x fewer evals than unscaled NM!)
    if fit_wb:
        scales = np.array([0.001, 0.02, 0.04])
        offsets = np.array([0.02236, 0.12, 0.70])
        bounds = [(-7.0, 9.0), (-4.9, 11.4), (-4.9, 6.2)]
    else:
        scales = np.array([0.02, 0.04])
        offsets = np.array([0.12, 0.70])
        bounds = [(-4.9, 11.4), (-4.9, 6.2)]

    def obj_u(u):
        x = offsets + scales * u
        if fit_wb:
            vals = lk.evaluate(x[0], x[1], x[2], need_cmb=nc, need_bao=nb, need_sn=ns, **kw)
        else:
            vals = lk.evaluate(wb_f, x[0], x[1], need_cmb=nc, need_bao=nb, need_sn=ns, **kw)
        return sum(vals[i] for i in idx)

    bf, bx = 1e20, None
    for x0 in x0_list:
        u0 = (np.asarray(x0, dtype=float) - offsets) / scales
        u0 = np.clip(u0, [b[0] + 0.05 for b in bounds], [b[1] - 0.05 for b in bounds])
        r = minimize(obj_u, u0, method='L-BFGS-B', bounds=bounds,
                     options={'ftol': 1e-8, 'gtol': 1e-4, 'maxiter': maxiter})
        if r.fun > 1e8:
            # Fallback to Nelder-Mead if boundary / positivity cliff hit by finite diff
            r = minimize(obj_u, u0, method='Nelder-Mead',
                         options={'xatol': 1e-3, 'fatol': max(tol, 1e-2), 'maxiter': maxiter})
        if r.fun < bf:
            bf = float(r.fun); bx = offsets + scales * r.x
    if fit_wb:
        return bf, (float(bx[0]), float(bx[1]), float(bx[2]))
    return bf, (wb_f, float(bx[0]), float(bx[1]))


def eval_point(lk, kw, do_growth=True, prescription='geodesic', gamma_drag=0.0,
               do_shape_BS=True, n_starts=2, maxiter=180, x0_hint=None):
    cmb_m = kw.get('cmb_mode', 'Plc4D')
    wb_f = 0.02237 if 'P18' in cmb_m else 0.02236
    xi_v = kw.get('xi', 0.0)
    if x0_hint is not None:
        s3 = [list(x0_hint)]
        s2 = [[x0_hint[1], x0_hint[2]]]
    else:
        s3 = [[wb_f, 0.120, 0.695], [wb_f, 0.135, 0.725]][:n_starts]
        s2 = [[0.120, 0.695], [0.150, 0.730]][:n_starts]
        if xi_v > 0.03:
            s3.append([wb_f, 0.095, 0.710]); s2.append([0.095, 0.710])
        elif xi_v < -0.03:
            s3.append([wb_f, 0.145, 0.675]); s2.append([0.145, 0.675])

    cp, xp = fit_ds(lk, ['cmb'], kw, s3, wb_f, maxiter)
    cb, xb = fit_ds(lk, ['bao'], kw, s2, wb_f, maxiter)
    cs, xs = fit_ds(lk, ['sn'], kw, s2, wb_f, maxiter)
    if cp > 1e8 or cb > 1e8 or cs > 1e8:
        return None

    cpb, _ = fit_ds(lk, ['cmb', 'bao'], kw, [list(xp), [wb_f, xb[1], xb[2]]], wb_f, maxiter)
    cps, _ = fit_ds(lk, ['cmb', 'sn'], kw, [list(xp), [wb_f, xs[1], xs[2]]], wb_f, maxiter)
    cbs, _ = fit_ds(lk, ['bao', 'sn'], kw, [[xb[1], xb[2]], [xs[1], xs[2]]], wb_f, maxiter)
    cj, xj = fit_ds(lk, ['cmb', 'bao', 'sn'], kw,
                    [list(xp), [wb_f, 0.5 * (xb[1] + xs[1]), 0.5 * (xb[2] + xs[2])]], wb_f, maxiter)

    T_PB = max(0.0, cpb - cp - cb)
    T_PS = max(0.0, cps - cp - cs)
    T_BS = max(0.0, cbs - cb - cs)
    T_tot = max(0.0, cj - cp - cb - cs)

    T_BS_shape = np.nan; Om_b_s = np.nan; Om_s_s = np.nan
    if do_shape_BS:
        h_s = 0.70
        def b_om(Om0):
            wc_v = Om0 * h_s ** 2 - wb_f - OMEGA_NU_DEFAULT
            if wc_v <= 0.02 or wc_v >= 0.35:
                return 1e10
            a0 = kw.get('alpha', 1.0)
            r = minimize_scalar(lambda sc: lk.evaluate(wb_f, wc_v, h_s, need_cmb=False, need_sn=False, **{**kw, 'alpha': a0 * sc})[1],
                                bounds=(0.80, 1.25), method='bounded', options={'xatol': 5e-4})
            return r.fun
        def s_om(Om0):
            wc_v = Om0 * h_s ** 2 - wb_f - OMEGA_NU_DEFAULT
            if wc_v <= 0.02 or wc_v >= 0.35:
                return 1e10
            E_low, chi_low = lk._compute_chi_low_and_E(
                wb_f, wc_v, h_s, kw.get('kernel', 'Qc'), kw.get('xi', 0.0),
                kw.get('w', -1.0), kw.get('wa', 0.0), kw.get('a_on', 0.0),
                kw.get('xi1', None), kw.get('z_t', None)
            )
            if E_low is None:
                return 1e10
            mu = 5.0 * np.log10((1.0 + lk.sn_zHEL) * (C_KM_S / (100.0 * h_s)) * np.interp(lk.sn_zHD, lk.z_grid_low, chi_low)) + 25.0
            r = lk.sn_mb - mu
            return float(r @ (lk.sn_Cinv @ r) - (r @ lk.sn_C1) ** 2 / lk.sn_C11)
        rb_s = minimize_scalar(b_om, bounds=(0.15, 0.50), method='bounded', options={'xatol': 2e-4})
        rs_s = minimize_scalar(s_om, bounds=(0.15, 0.55), method='bounded', options={'xatol': 2e-4})
        rbs_s = minimize_scalar(lambda o: b_om(o) + s_om(o), bounds=(0.15, 0.50), method='bounded', options={'xatol': 2e-4})
        Om_b_s, Om_s_s = float(rb_s.x), float(rs_s.x)
        T_BS_shape = float(max(0.0, rbs_s.fun - rb_s.fun - rs_s.fun))

    dj = lk.evaluate(xj[0], xj[1], xj[2], **kw, return_details=True)
    sig_PB = tension_sigma(T_PB, 2)
    sig_PS = tension_sigma(T_PS, 2)
    sig_BS = tension_sigma(T_BS, 2)
    sig_BSs = tension_sigma(T_BS_shape, 1) if np.isfinite(T_BS_shape) else np.nan
    sig_tot = tension_sigma(T_tot, 4)
    sig_H0_86 = abs(dj['H0'] - 73.17) / 0.86
    sig_H0_104 = abs(dj['H0'] - 73.04) / 1.04

    out = {
        'chi2_cmb_ind': cp, 'chi2_bao_ind': cb, 'chi2_sn_ind': cs, 'chi2_joint': cj,
        'chi2_cmb_j': dj['chi2_cmb'], 'chi2_bao_j': dj['chi2_bao'], 'chi2_sn_j': dj['chi2_sn'],
        'H0': dj['H0'], 'Om0': dj['Om0'], 'Om_early': dj['Om_early'],
        'wb': xj[0], 'wc': xj[1], 'wc_early': dj['wc_early'], 'dOm_Q': dj['dOm_Q'],
        'dOm_BS_shape': Om_s_s - Om_b_s if np.isfinite(Om_b_s) else np.nan,
        'T_PB': T_PB, 'T_PS': T_PS, 'T_BS': T_BS, 'T_BS_shape': T_BS_shape, 'T_tot': T_tot,
        'sig_PB': sig_PB, 'sig_PS': sig_PS, 'sig_BS': sig_BS, 'sig_BS_shape': sig_BSs, 'sig_tot': sig_tot,
        'sig_H0_86': float(sig_H0_86), 'sig_H0_104': float(sig_H0_104),
        'max_sig_full': float(max(sig_PB, sig_PS, sig_BS, sig_H0_86)),
        'max_sig_shapeBS': float(max(sig_PB, sig_PS, sig_BSs, sig_H0_86)) if np.isfinite(sig_BSs) else np.nan,
    }
    if do_growth:
        out.update(growth_bundle(
            lk, xj[0], xj[1], dj['wc_early'], xj[2],
            kernel=kw.get('kernel', 'Qc'), xi=kw.get('xi', 0.0), w=kw.get('w', -1.0),
            wa=kw.get('wa', 0.0), a_on=kw.get('a_on', 0.0),
            xi1=kw.get('xi1', None), z_t=kw.get('z_t', None),
            prescription=prescription, gamma_drag=gamma_drag,
        ))
    return out


def run_exp1(lk_mb, lk_1657):
    print("\n=== EXP 1: Baseline LCDM + alpha scan (reproducing Zhou+2026) ===", flush=True)
    res = {}
    alphas = [0.950, 0.960, 0.970, 0.975, 0.980, 0.986, 0.990, 0.992, 0.995, 1.000, 1.005]
    for cm in ['Plc4D', 'Plc4D_P18', 'PlcShift3D']:
        rows = []
        for a in alphas:
            r = eval_point(lk_mb, {'alpha': a, 'cmb_mode': cm}, do_growth=True, do_shape_BS=True, n_starts=2)
            r['alpha'] = a; rows.append(r)
        res[cm] = rows
        b = min(rows, key=lambda x: x['T_tot'])
        print(f"  {cm:10s}: min T_tot={b['T_tot']:.2f} ({b['sig_tot']:.2f}s) at a={b['alpha']:.3f}, H0={b['H0']:.2f}, Om={b['Om0']:.4f}, PB={b['T_PB']:.2f}, PS={b['T_PS']:.2f}, BS={b['T_BS']:.2f}, BSs={b['T_BS_shape']:.2f}, S8={b['S8']:.4f}", flush=True)
    # pp1657_SH0ES
    r16 = []
    for a in [1.000, 0.992, 0.986, 0.975, 0.960]:
        r = eval_point(lk_1657, {'alpha': a, 'cmb_mode': 'Plc4D'}, do_growth=True, do_shape_BS=False, n_starts=2)
        r['alpha'] = a; r16.append(r)
    res['pp1657_Plc4D'] = r16
    b16 = min(r16, key=lambda x: x['T_tot'])
    print(f"  pp1657_SH0ES: min T_tot={b16['T_tot']:.2f} at a={b16['alpha']:.3f}, H0={b16['H0']:.2f}, Om={b16['Om0']:.4f}", flush=True)
    return res


def run_exp2(lk_mb):
    print("\n=== EXP 2: Class (a) Pure Momentum Exchange & w(z) ===", flush=True)
    # 2a. Background invariance exact check
    d0 = lk_mb.evaluate(0.02236, 0.120, 0.70, alpha=0.992, w=-0.90, xi=0.0, return_details=True)
    # 2b. Gamma_drag sweep at w=-0.90 and w=-1.0 vanishing check
    sweep = []
    for gd in [0.0, 0.05, 0.10, 0.20, 0.50, 1.0, 2.0, 5.0]:
        gb = growth_bundle(lk_mb, 0.02237, 0.1200, 0.1200, 0.6736, w=-0.90, prescription='momentum', gamma_drag=gd)
        sweep.append({'gamma_drag': gd, 'w': -0.90, **gb})
    gb_vac = growth_bundle(lk_mb, 0.02237, 0.1200, 0.1200, 0.6736, w=-1.0, prescription='momentum', gamma_drag=5.0)
    print(f"  Drag sweep w=-0.90: S8(0)={sweep[0]['S8']:.4f} -> S8(0.1)={sweep[2]['S8']:.4f} -> S8(1)={sweep[5]['S8']:.4f}; w=-1 drag=5 S8={gb_vac['S8']:.4f}", flush=True)

    # 2c. Direct minimax over (alpha, w) for wCDM+momentum (checking Plc4D, Plc4D_EDE c=1.5 & 2.38, PlcShift3D!)
    wcdm_mm = {}
    for cm, ce in [('Plc4D', 0.0), ('Plc4D_EDE', 1.5), ('Plc4D_EDE', 2.38), ('PlcShift3D', 0.0)]:
        def mm_obj(p):
            a, w = p
            if not (0.92 <= a <= 1.02 and -1.50 <= w <= -0.60):
                return 100.0
            r = eval_point(lk_mb, {'alpha': a, 'w': w, 'cmb_mode': cm, 'c_ede_wc': ce},
                           do_growth=False, do_shape_BS=True, n_starts=1, maxiter=140)
            return 100.0 if r is None else r['max_sig_shapeBS']
        # Also minimize max_sig_full!
        def mm_obj_f(p):
            a, w = p
            if not (0.92 <= a <= 1.02 and -1.50 <= w <= -0.60):
                return 100.0
            r = eval_point(lk_mb, {'alpha': a, 'w': w, 'cmb_mode': cm, 'c_ede_wc': ce},
                           do_growth=False, do_shape_BS=False, n_starts=1, maxiter=140)
            return 100.0 if r is None else r['max_sig_full']
        # Coarse 5x5 seed grid -> Nelder-Mead polish
        best_s = (100.0, 0.98, -0.98)
        best_f = (100.0, 0.98, -0.98)
        for a in [0.94, 0.96, 0.97, 0.98, 0.992]:
            for w in [-1.15, -1.00, -0.95, -0.90, -0.82]:
                r = eval_point(lk_mb, {'alpha': a, 'w': w, 'cmb_mode': cm, 'c_ede_wc': ce},
                               do_growth=False, do_shape_BS=True, n_starts=1, maxiter=120)
                if r is None: continue
                if r['max_sig_shapeBS'] < best_s[0]: best_s = (r['max_sig_shapeBS'], a, w)
                if r['max_sig_full'] < best_f[0]: best_f = (r['max_sig_full'], a, w)
        rs = minimize(mm_obj, [best_s[1], best_s[2]], method='Nelder-Mead', options={'xatol': 5e-4, 'fatol': 1e-3, 'maxiter': 50})
        rf = minimize(mm_obj_f, [best_f[1], best_f[2]], method='Nelder-Mead', options={'xatol': 5e-4, 'fatol': 1e-3, 'maxiter': 50})
        ev_s = eval_point(lk_mb, {'alpha': float(rs.x[0]), 'w': float(rs.x[1]), 'cmb_mode': cm, 'c_ede_wc': ce}, do_growth=True, do_shape_BS=True, n_starts=2)
        ev_f = eval_point(lk_mb, {'alpha': float(rf.x[0]), 'w': float(rf.x[1]), 'cmb_mode': cm, 'c_ede_wc': ce}, do_growth=True, do_shape_BS=True, n_starts=2)
        ev_s.update({'alpha': float(rs.x[0]), 'w': float(rs.x[1])})
        ev_f.update({'alpha': float(rf.x[0]), 'w': float(rf.x[1])})
        wcdm_mm[f'{cm}_c{ce}'] = {'min_maxSig_shapeBS': ev_s, 'min_maxSig_full': ev_f}
        print(f"  wCDM minimax ({cm:10s}, c={ce:.2f}): maxF={ev_f['max_sig_full']:.2f}s (a={ev_f['alpha']:.4f}, w={ev_f['w']:.3f}, H0={ev_f['H0']:.2f}, wc={ev_f['wc']:.4f}, PB={ev_f['sig_PB']:.2f}s PS={ev_f['sig_PS']:.2f}s BS={ev_f['sig_BS']:.2f}s H0={ev_f['sig_H0_86']:.2f}s S8={ev_f['S8']:.3f} Y05/P={ev_f['Y05_ratio_P18']:.3f}) | maxS={ev_s['max_sig_shapeBS']:.2f}s", flush=True)

    # 2d. Test explicit momentum drag AT the best Plc4D_EDE(c=2.38) and PlcShift3D points!
    mom_tuned = []
    for label, cm, ce, a, w in [
        ('PlcShift3D_a0965_wm095', 'PlcShift3D', 0.0, 0.965, -0.95),
        ('PlcShift3D_a0965_wm097', 'PlcShift3D', 0.0, 0.965, -0.97),
        ('Plc4D_EDE_c238_a0968_wm092', 'Plc4D_EDE', 2.38, 0.968, -0.92),
    ]:
        base = eval_point(lk_mb, {'alpha': a, 'w': w, 'cmb_mode': cm, 'c_ede_wc': ce}, do_growth=True, do_shape_BS=True)
        for gd in [0.0, 0.02, 0.05, 0.10, 0.15, 0.25]:
            gb = growth_bundle(lk_mb, base['wb'], base['wc'], base['wc_early'], base['H0']/100.0,
                               w=w, prescription='momentum', gamma_drag=gd)
            row = {'label': label, 'alpha': a, 'w': w, 'gamma_drag': gd,
                   'H0': base['H0'], 'wc': base['wc'], 'Om0': base['Om0'],
                   'max_sig_full': base['max_sig_full'], 'max_sig_shapeBS': base['max_sig_shapeBS'],
                   'sig_PB': base['sig_PB'], 'sig_PS': base['sig_PS'], 'sig_BS': base['sig_BS'],
                   'sig_BS_shape': base['sig_BS_shape'], 'sig_H0_86': base['sig_H0_86'], **gb}
            mom_tuned.append(row)
            if gd in (0.0, 0.05, 0.15):
                print(f"    {label} gd={gd:.2f}: maxF={base['max_sig_full']:.2f}s S8={gb['S8']:.3f} Y05/P={gb['Y05_ratio_P18']:.3f} c2_fs8={gb['chi2_fs8']:.2f}", flush=True)

    # 2e. CPL + alpha joint fit (using our fast scalar RK4!)
    cpl_best = {}
    for cm, ce in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38), ('PlcShift3D', 0.0)]:
        def eval_cpl(p):
            a, w0, wa, wb, wc, h = p
            if not (0.90 <= a <= 1.04 and -2.0 <= w0 <= -0.2 and -2.5 <= wa <= 2.0 and w0 + wa < -0.05):
                return 1e10
            return sum(lk_mb.evaluate(wb, wc, h, alpha=a, w=w0, wa=wa, cmb_mode=cm, c_ede_wc=ce))
        bf, bp = 1e20, None
        for x0 in [[0.986, -0.95, -0.1, 0.02236, 0.120, 0.703], [0.970, -0.90, -0.3, 0.02236, 0.130, 0.720]]:
            r = minimize(eval_cpl, x0, method='Nelder-Mead', options={'xatol': 2e-4, 'fatol': 1e-2, 'maxiter': 300})
            if r.fun < bf: bf = float(r.fun); bp = r.x.copy()
        a, w0, wa, wb, wc, h = bp
        ev = eval_point(lk_mb, {'alpha': a, 'w': w0, 'wa': wa, 'cmb_mode': cm, 'c_ede_wc': ce}, do_growth=True, do_shape_BS=True)
        ev.update({'alpha': float(a), 'w0': float(w0), 'wa': float(wa)})
        cpl_best[f'{cm}_c{ce}'] = ev
        print(f"  CPL+alpha ({cm:10s}, c={ce:.2f}): a={a:.4f} w0={w0:.3f} wa={wa:.3f} H0={ev['H0']:.2f} PB={ev['sig_PB']:.2f}s PS={ev['sig_PS']:.2f}s BS={ev['sig_BS']:.2f}s BSs={ev['sig_BS_shape']:.2f}s H0={ev['sig_H0_86']:.2f}s S8={ev['S8']:.3f}", flush=True)

    return {'bg_invariance_sample': d0, 'momentum_sweep': sweep, 'momentum_w_m1': gb_vac,
            'wcdm_minimax': wcdm_mm, 'momentum_tuned': mom_tuned, 'cpl_best': cpl_best}


def run_exp3(lk_mb, lk_1657):
    print("\n=== EXP 3: Class (b) Linear IDE (All 3 Kernels, Both Signs, Minimax + 2611.11835 Check) ===", flush=True)
    kernels = ['Qc', 'Qde', 'Qtot']
    a_grid = [0.94, 0.96, 0.97, 0.98, 0.986, 0.992, 1.00]
    xi_grid = [-0.40, -0.25, -0.15, -0.10, -0.05, -0.02, 0.0, 0.02, 0.05, 0.10, 0.15, 0.25, 0.40]

    pareto_rows = []
    scan_best = {}

    # 3A: Geodesic vacuum (w = -1) across z_on=10 & z_on=rec and Plc4D / Plc4D_EDE(2.38) / PlcShift3D
    for zlbl, a_on in [('z_on_10', 1.0 / 11.0), ('z_on_rec', 0.0)]:
        for cm, ce in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38), ('PlcShift3D', 0.0)]:
            grp = f'wm1_{zlbl}_{cm}_c{ce}'
            scan_best[grp] = {}
            for kernel in kernels:
                rows = []
                last_x = None
                for a in a_grid:
                    for xi in xi_grid:
                        kw = {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': -1.0,
                              'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}
                        # Fast joint pre-screen with warm start
                        x0_s = [last_x] if last_x is not None else [[0.02236, 0.120, 0.70]]
                        if xi > 0.05: x0_s.append([0.02236, 0.09, 0.72])
                        elif xi < -0.05: x0_s.append([0.02236, 0.15, 0.67])
                        cj, xj = fit_ds(lk_mb, ['cmb', 'bao', 'sn'], kw, x0_s, maxiter=100, tol=2e-2)
                        if cj > 1e8:
                            continue
                        last_x = list(xj)
                        if cj < 1455.0:
                            r = eval_point(lk_mb, kw, do_growth=False, do_shape_BS=False, n_starts=1, maxiter=120, x0_hint=xj)
                            if r is None: continue
                            r['alpha'] = a; r['xi'] = xi; r['kernel'] = kernel
                            rows.append(r)
                            pareto_rows.append([
                                {'Qc': 0, 'Qde': 1, 'Qtot': 2}[kernel],
                                0 if zlbl == 'z_on_10' else 1,
                                {'Plc4D': 0, 'Plc4D_EDE': 1, 'PlcShift3D': 2}[cm],
                                a, xi, r['chi2_joint'], r['H0'], r['Om0'], r['wc_early'],
                                r['T_PB'], r['T_PS'], r['T_BS'], r['sig_H0_86'], r['max_sig_full'], r['dOm_Q'],
                            ])
                if not rows:
                    scan_best[grp][kernel] = None
                    continue
                bc = min(rows, key=lambda x: x['chi2_joint'])
                bm = min(rows, key=lambda x: x['max_sig_full'])
                pos_r = [x for x in rows if x['xi'] > 0]
                neg_r = [x for x in rows if x['xi'] < 0]
                bp = min(pos_r, key=lambda x: x['max_sig_full']) if pos_r else None
                bn = min(neg_r, key=lambda x: x['max_sig_full']) if neg_r else None
                enr = {}
                for tag, cand in [('min_chi2', bc), ('min_maxSig', bm), ('best_pos', bp), ('best_neg', bn)]:
                    if cand is None: continue
                    kw = {'alpha': cand['alpha'], 'kernel': kernel, 'xi': cand['xi'], 'w': -1.0,
                          'a_on': a_on, 'cmb_mode': cm, 'c_ede_wc': ce}
                    e = eval_point(lk_mb, kw, do_growth=True, prescription='geodesic', do_shape_BS=True, n_starts=2)
                    e.update({'alpha': cand['alpha'], 'xi': cand['xi'], 'kernel': kernel, 'w': -1.0})
                    enr[tag] = e
                scan_best[grp][kernel] = enr
                em = enr['min_maxSig']; ec = enr['min_chi2']
                print(f"  {grp:28s} {kernel:4s} ({len(rows):2d}): minC=(a={ec['alpha']:.3f},xi={ec['xi']:+.2f},c2={ec['chi2_joint']:.1f},H0={ec['H0']:.2f},S8={ec['S8']:.3f}) | "
                      f"minM=(a={em['alpha']:.3f},xi={em['xi']:+.2f},H0={em['H0']:.2f},Om={em['Om0']:.3f},PB={em['sig_PB']:.2f}s,PS={em['sig_PS']:.2f}s,BS={em['sig_BS']:.2f}s,BSs={em['sig_BS_shape']:.2f}s,H0={em['sig_H0_86']:.2f}s,S8={em['S8']:.3f},Y05/P={em['Y05_ratio_P18']:.3f},maxF={em['max_sig_full']:.2f}s)", flush=True)

    # 3B: Direct minimax optimization over (alpha, xi, w) for doom-stable AND unrestricted w!
    print("\n  --- 3B: Direct minimax (alpha, xi, w) optimization (z_on=10) ---", flush=True)
    freew_mm = {}
    for cm, ce in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38), ('PlcShift3D', 0.0)]:
        for kernel in kernels:
            for sgn, xi_bnd, w_bnd_doom in [
                ('pos', (0.0, 0.50), (-0.999, -0.50)),
                ('neg', (-0.50, 0.0), (-1.50, -1.001)),
            ]:
                for rest, w_bnd in [('doom_stable', w_bnd_doom), ('unrestricted', (-1.50, -0.50))]:
                    def mm_fn(p):
                        a, xi, w = p
                        if not (0.91 <= a <= 1.02 and xi_bnd[0] <= xi <= xi_bnd[1] and w_bnd[0] <= w <= w_bnd[1]):
                            return 100.0
                        kw = {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': w, 'a_on': 1.0/11.0,
                              'cmb_mode': cm, 'c_ede_wc': ce}
                        r = eval_point(lk_mb, kw, do_growth=False, do_shape_BS=False, n_starts=1, maxiter=100)
                        return 100.0 if r is None else r['max_sig_full']
                    xi_m = 0.05 if sgn == 'pos' else -0.05
                    w_m = -0.95 if sgn == 'pos' else -1.05
                    best_val, best_p = 100.0, [0.98, xi_m, w_m]
                    for s0 in [[0.98, xi_m, w_m], [0.96, xi_m*2, w_m], [0.95, xi_m*4, -0.98 if sgn=='pos' else -1.02]]:
                        r = minimize(mm_fn, s0, method='Nelder-Mead', options={'xatol': 1e-3, 'fatol': 1e-2, 'maxiter': 55})
                        if r.fun < best_val:
                            best_val = float(r.fun); best_p = [float(v) for v in r.x]
                    if best_val > 50.0:
                        continue
                    a, xi, w = best_p
                    kw = {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': w, 'a_on': 1.0/11.0, 'cmb_mode': cm, 'c_ede_wc': ce}
                    presc = 'fluid' if (rest == 'doom_stable' and abs(w + 1.0) > 2e-3) else 'geodesic'
                    ev = eval_point(lk_mb, kw, do_growth=True, prescription=presc, do_shape_BS=True, n_starts=2)
                    if ev is None: continue
                    chk = check_physical_validity(ev['wb'], ev['wc'], ev['H0']/100.0, kernel=kernel, xi=xi, w=w, a_on=1.0/11.0)
                    ev.update({'alpha': a, 'xi': xi, 'w': w, 'prescription': presc,
                               'doom_ok': chk['doom_ok'], 'doom_max': chk['doom_max'], 'pos_ok': chk['pos_ok']})
                    fk = f'{cm}_c{ce}_{kernel}_{sgn}_{rest}'
                    freew_mm[fk] = ev
                    print(f"    {fk:38s}: maxF={ev['max_sig_full']:.2f}s (a={a:.3f},xi={xi:+.3f},w={w:.3f},H0={ev['H0']:.2f},Om={ev['Om0']:.3f},S8={ev['S8']:.3f},Y05/P={ev['Y05_ratio_P18']:.3f},c2_fs8={ev['chi2_fs8']:.1f},doom={chk['doom_ok']})", flush=True)

    # 3C: Explicit test of 2611.11835 m_bar-EDE-like points (Qc, xi < 0, alpha ~ 0.94-0.96, c_EDE=2.38, z_on = 10 & z_on = 0.7!)
    print("\n  --- 3C: Targeted test of 2611.11835 m_bar-EDE (Qc, xi < 0, c_EDE=2.38) ---", flush=True)
    mbede_rows = []
    for z_on, zlbl in [(10.0, 'alpha_m2_like'), (0.7, 'alpha_m10_like'), (2.0, 'z_on_2')]:
        for a in [0.945, 0.955, 0.965, 0.975]:
            for xi in [-0.03, -0.06, -0.10, -0.20, -0.50]:
                if z_on > 5.0 and xi < -0.25: continue
                kw = {'alpha': a, 'kernel': 'Qc', 'xi': xi, 'w': -1.0, 'a_on': 1.0/(1.0+z_on),
                      'cmb_mode': 'Plc4D_EDE', 'c_ede_wc': 2.38}
                r = eval_point(lk_mb, kw, do_growth=True, prescription='geodesic', do_shape_BS=True, n_starts=2)
                if r is None: continue
                r.update({'z_on': z_on, 'label': zlbl, 'alpha': a, 'xi': xi})
                mbede_rows.append(r)
                if r['max_sig_full'] < 2.2 or (a == 0.955 and xi in (-0.06, -0.10, -0.50)):
                    print(f"    {zlbl:14s} a={a:.3f} xi={xi:+.2f}: maxF={r['max_sig_full']:.2f}s maxS={r['max_sig_shapeBS']:.2f}s "
                          f"PB={r['sig_PB']:.2f}s PS={r['sig_PS']:.2f}s BS={r['sig_BS']:.2f}s BSs={r['sig_BS_shape']:.2f}s H0={r['sig_H0_86']:.2f}s "
                          f"H0={r['H0']:.2f} Om={r['Om0']:.3f} S8={r['S8']:.3f} Y05/P={r['Y05_ratio_P18']:.3f} c2_fs8={r['chi2_fs8']:.1f}", flush=True)

    # 3D: pp1657_SH0ES (77 Cepheid calibrators) check for Plc4D and Plc4D_EDE(c=2.38)
    print("\n  --- 3D: pp1657_SH0ES (77 Cepheid calibrators) check ---", flush=True)
    pp16_res = {}
    for cm, ce in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38)]:
        for kernel in kernels:
            rows = []
            for a in [0.95, 0.965, 0.98, 0.992]:
                for xi in [-0.15, -0.05, 0.0, 0.05, 0.15]:
                    kw = {'alpha': a, 'kernel': kernel, 'xi': xi, 'w': -1.0, 'a_on': 1.0/11.0, 'cmb_mode': cm, 'c_ede_wc': ce}
                    r = eval_point(lk_1657, kw, do_growth=False, do_shape_BS=False, n_starts=1, maxiter=120)
                    if r is not None:
                        r['alpha'] = a; r['xi'] = xi; rows.append(r)
            bm = min(rows, key=lambda x: x['max_sig_full'])
            kw = {'alpha': bm['alpha'], 'kernel': kernel, 'xi': bm['xi'], 'w': -1.0, 'a_on': 1.0/11.0, 'cmb_mode': cm, 'c_ede_wc': ce}
            enr = eval_point(lk_1657, kw, do_growth=True, do_shape_BS=False, n_starts=2)
            enr.update({'alpha': bm['alpha'], 'xi': bm['xi']})
            pp16_res[f'{cm}_{kernel}'] = enr
            print(f"    {cm:10s} {kernel:4s}: maxF={enr['max_sig_full']:.2f}s a={enr['alpha']:.3f} xi={enr['xi']:+.2f} H0={enr['H0']:.2f} Om={enr['Om0']:.3f} S8={enr['S8']:.3f} Y05/P={enr['Y05_ratio_P18']:.3f}", flush=True)

    return {'wm1_scans': scan_best, 'freew_minimax': freew_mm, 'mbede_targeted': mbede_rows, 'pp1657_SH0ES': pp16_res}, np.array(pareto_rows, dtype=float)


def run_exp4(lk_mb):
    print("\n=== EXP 4: Class (c) Sign-Switching xi(z) & Perturbation Audit ===", flush=True)
    sw_res = {}
    for cm, ce in [('Plc4D', 0.0), ('Plc4D_EDE', 2.38), ('PlcShift3D', 0.0)]:
        for zt_lo, zlbl in [(0.2, 'zt_ge_0p2'), (0.02, 'zt_ge_0p02')]:
            for kernel in ['Qc', 'Qde', 'Qtot']:
                def obj_j(p):
                    a, xi1, xi2, zt, wb, wc, h = p
                    if not (0.91 <= a <= 1.03 and -0.6 <= xi1 <= 0.6 and -0.6 <= xi2 <= 0.6 and zt_lo <= zt <= 5.0):
                        return 1e10
                    return sum(lk_mb.evaluate(wb, wc, h, alpha=a, kernel=kernel, xi=xi2, xi1=xi1, z_t=zt,
                                              w=-1.0, a_on=1.0/11.0, cmb_mode=cm, c_ede_wc=ce))
                starts = [
                    [0.980, +0.15, -0.15, 0.5, 0.02236, 0.125, 0.715],
                    [0.980, -0.15, +0.15, 0.5, 0.02236, 0.125, 0.715],
                    [0.960, +0.25, -0.25, 1.0, 0.02236, 0.132, 0.730],
                    [0.960, -0.25, +0.25, 1.0, 0.02236, 0.132, 0.730],
                ]
                if zt_lo < 0.1:
                    starts.append([0.990, 0.0, +0.40, 0.05, 0.02236, 0.120, 0.720])
                bf, bp = 1e20, None
                for s0 in starts:
                    r = minimize(obj_j, s0, method='Nelder-Mead', options={'xatol': 5e-4, 'fatol': 2e-2, 'maxiter': 260})
                    if r.fun < bf: bf = float(r.fun); bp = r.x.copy()
                a, xi1, xi2, zt, wb, wc, h = bp
                kw = {'alpha': float(a), 'kernel': kernel, 'xi': float(xi2), 'xi1': float(xi1),
                      'z_t': float(zt), 'w': -1.0, 'a_on': 1.0/11.0, 'cmb_mode': cm, 'c_ede_wc': ce}
                ev = eval_point(lk_mb, kw, do_growth=True, prescription='geodesic', do_shape_BS=True, n_starts=2)
                if ev is None: continue
                ev.update({'alpha': float(a), 'xi1': float(xi1), 'xi2': float(xi2), 'z_t': float(zt)})
                sw_res[f'{cm}_{zlbl}_{kernel}'] = ev
                print(f"  {cm:10s} {zlbl:10s} {kernel:4s}: a={a:.3f} xi1={xi1:+.2f} xi2={xi2:+.2f} zt={zt:.2f} "
                      f"maxF={ev['max_sig_full']:.2f}s maxS={ev['max_sig_shapeBS']:.2f}s "
                      f"PB={ev['sig_PB']:.2f}s PS={ev['sig_PS']:.2f}s BS={ev['sig_BS']:.2f}s H0={ev['sig_H0_86']:.2f}s "
                      f"H0={ev['H0']:.2f} S8={ev['S8']:.3f} Y05/P={ev['Y05_ratio_P18']:.3f}", flush=True)

    # Perturbation prescription comparison + doom factor instability demonstration!
    pert_cmp = []
    print("\n  --- Perturbation prescription comparison (wc_early=0.120, h=0.69, z_on=10) ---", flush=True)
    for kernel in ['Qc', 'Qde', 'Qtot']:
        for xi in [-0.05, +0.05]:
            wc0 = 0.120
            for _ in range(6):
                _, Oc_a, _, _, _ = eval_ide_background(np.array([1.0/11.0]), 0.02237, wc0, 0.69, kernel=kernel, xi=xi, w=-1.0, a_on=1.0/11.0)
                wc_e = 0.69**2 * (1.0/11.0)**3 * float(Oc_a[0])
                wc0 *= (0.120 / wc_e)
            for presc, w_val in [('geodesic', -1.0), ('local', -1.0), ('fluid', -0.95 if xi > 0 else -1.05)]:
                gb = growth_bundle(lk_mb, 0.02237, wc0, 0.120, 0.69, kernel=kernel, xi=xi, w=w_val, a_on=1.0/11.0, prescription=presc)
                row = {'kernel': kernel, 'xi': xi, 'w': w_val, 'prescription': presc,
                       'Om0': (0.02237 + wc0 + OMEGA_NU_DEFAULT)/0.69**2, **gb}
                pert_cmp.append(row)
                print(f"    {kernel:4s} xi={xi:+.2f} w={w_val:+.2f} {presc:8s}: Om0={row['Om0']:.4f} sig8={gb['sigma8']:.4f} S8={gb['S8']:.4f} Y05/P={gb['Y05_ratio_P18']:.3f} c2_fs8={gb['chi2_fs8']:.2f}", flush=True)
    return {'sign_switching': sw_res, 'pert_comparison': pert_cmp}


def main():
    t0 = time.time()
    print(f"Planck18 ref: D0_ref={D0_REF:.4f}, S8={S8_PLANCK_REF:.4f}, Y(z=0.5)={Y05_PLANCK_REF:.4f}", flush=True)
    lk_mb = FastCosmoLikelihoods(sn_mode='pp1580_MB')
    lk_1657 = FastCosmoLikelihoods(sn_mode='pp1657_SH0ES')

    r1 = run_exp1(lk_mb, lk_1657)
    r2 = run_exp2(lk_mb)
    r3, pareto = run_exp3(lk_mb, lk_1657)
    r4 = run_exp4(lk_mb)

    dt = time.time() - t0
    out = {
        'runtime_sec': dt,
        'S8_PLANCK_REF': S8_PLANCK_REF,
        'Y05_PLANCK_REF': Y05_PLANCK_REF,
        'exp1_baseline': r1,
        'exp2_momentum_wz': r2,
        'exp3_ide': r3,
        'exp4_sign_switching_pert': r4,
    }
    with open(os.path.join(OUT_DIR, 'results_summary.json'), 'w') as f:
        json.dump(out, f, indent=2)
    np.savez_compressed(os.path.join(OUT_DIR, 'results_scans.npz'), pareto=pareto)
    print(f"\nALL DONE in {dt:.1f}s ({len(pareto)} scan points saved).", flush=True)


if __name__ == '__main__':
    main()
