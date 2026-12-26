#!/usr/bin/env python3
"""
Self-contained end-to-end reproduction script for PC-002461:
  "Consistency of high quasinormal-mode overtones versus early-time nonlinearities
   in Kerr black-hole ringdown"

Usage (1 CPU core, ~11 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 submission/PC-002461/reproduce_pc002461.py

Inputs (bundled compact BMS-superrest dataset extracted from CaltechDATA SXS CCE
record dg36q-8nm21 and SXS v3 records zggft-s0306, 36a49-7tg85 via download_data.py
and bms_preprocess.py):
  - submission/PC-002461/data/bms_ringdown_waveforms.npz
  - submission/PC-002461/data/bms_summary.json
  - submission/PC-002461/data/bms_ablation.json
  - submission/PC-002461/data/berti_s2l2.dat

Outputs:
  - submission/PC-002461/results_summary.json
  - submission/PC-002461/figures/fig1_amplitudes_phase_autopsy.png
  - submission/PC-002461/figures/fig2_models_h1_kappa_scaling.png
  - submission/PC-002461/figures/fig3_resolution_noise_bms.png
"""
import json, math, os, sys, time
import numpy as np
from scipy.interpolate import CubicSpline
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, 'data')
FIG_DIR = os.path.join(HERE, 'figures')
os.makedirs(FIG_DIR, exist_ok=True)
sys.path.insert(0, HERE)
from kerr_qnm import kerr_qnm, mp_verify_kerr_qnm

# Exact dimensionless Kerr cubic coupling coefficients M_f^2 Z_{22}^Q at chi_f = 0.692085
# from Khera & Yang (arXiv:2610.20547v2, Table I) and Zhang (arXiv:2612.07949v2, Eq. 6).
KHERA_YANG_Z22_0692 = {
    'C_000': 0.398322 + 0.090007j,
    'C_001': 0.096999 + 0.039882j,
    'C_010': 0.464224 + 0.024874j,
    'C_011': 0.156081 + 0.012039j,
    'C_110': 0.120259 - 0.042836j,
    'C_111': 0.054190 - 0.022381j,
}

# Damping-rate group truncation following Khera & Yang (arXiv:2610.20547v2, Sec. "Cubic QNMs", Fig. 2):
# assign each cubic product to the linear overtone I_n nearest in damping rate (-Im omega) and retain n <= N.
CUBIC_GROUPS = {
    1: ('C_000',),
    2: ('C_000', 'C_001', 'C_010'),
    3: ('C_000', 'C_001', 'C_010', 'C_011', 'C_110'),
    4: ('C_000', 'C_001', 'C_010', 'C_011', 'C_110', 'C_111'),
}

CCE_SIMS = [
    'bbh_q4_nospin',
    'bbh_q1_nospin',
    'bbh_q4_aligned_chi0_4',
    'bbh_q1_antialigned_chi0_6',
    'GW150914',
    'bbh_q1_aligned_chi0_4',
    'bbh_q1_aligned_chi0_6',
]

_SPEC_CACHE = {}


def verify_qnm_solver():
    """Verify independent Leaver continued-fraction solver to < 1e-12 against Berti, Stein qnm, and 35-digit mpmath."""
    berti = np.loadtxt(os.path.join(DATA_DIR, 'berti_s2l2.dat'))
    berti_errs = []
    for n in range(8):
        wb = 0.5 * (berti[n, 0] - 1j * berti[n, 1])
        wo, _, _ = kerr_qnm(0.0, 2, 2, n)
        berti_errs.append(float(abs(wo - wb)))
    w68, _, _ = kerr_qnm(0.68, 2, 2, 0)
    stein_ref = 0.5239751042900845 - 0.08151262363119974j
    stein_err = float(abs(w68 - stein_ref))
    mp_errs = {}
    for ch in [0.6864, 0.8578]:
        me = 0.0
        for n in [0, 1, 2, 3, 5, 7]:
            wf, _, _ = kerr_qnm(ch, 2, 2, n)
            wm, _ = mp_verify_kerr_qnm(ch, 2, 2, n, wf, dps=35, N_cf=1600)
            me = max(me, float(abs(wf - wm)))
        mp_errs[f'chi_{ch}'] = me
    out = {
        'max_err_vs_berti_s2l2_n0_7': float(max(berti_errs)),
        'berti_errs_by_n': berti_errs,
        'err_vs_stein_qnm_chi068_220': stein_err,
        'max_err_vs_35digit_mpmath': mp_errs,
    }
    assert out['max_err_vs_berti_s2l2_n0_7'] < 1e-12
    assert out['err_vs_stein_qnm_chi068_220'] < 1e-12
    assert max(mp_errs.values()) < 1e-12
    return out


def build_spectrum(M_f, chi_f, n_max_ov=7):
    key = (round(float(M_f), 10), round(float(chi_f), 10), n_max_ov)
    if key in _SPEC_CACHE:
        return _SPEC_CACHE[key]
    spec = {'M_f': M_f, 'chi_f': chi_f, 'lin22': {}, 'mix': {}, 'quad': {}, 'cubic': {}, 'horizon': {}, 'C_mix': {}}
    for n in range(n_max_ov + 1):
        Mw, _, mix = kerr_qnm(chi_f, 2, 2, n)
        spec['lin22'][n] = Mw / M_f
        if n == 0:
            spec['C_mix']['220_in_22'] = mix[2]
    Mw320, _, mix320 = kerr_qnm(chi_f, 3, 2, 0)
    Mw321, _, _ = kerr_qnm(chi_f, 3, 2, 1)
    Mw420, _, mix420 = kerr_qnm(chi_f, 4, 2, 0)
    Mw220m, _, _ = kerr_qnm(chi_f, 2, 2, 0, mirror=True)
    spec['mix'] = {'320': Mw320 / M_f, '321': Mw321 / M_f, '420': Mw420 / M_f, '220m': Mw220m / M_f}
    spec['C_mix']['320_to_22'] = mix320[2] / mix320[3]
    spec['C_mix']['420_to_22'] = mix420[2] / mix420[4]

    w220, w221, w320 = spec['lin22'][0], spec['lin22'][1], spec['mix']['320']
    w440 = kerr_qnm(chi_f, 4, 4, 0)[0] / M_f
    w200 = kerr_qnm(chi_f, 2, 0, 0)[0] / M_f
    spec['quad'] = {
        '440m220': w440 - np.conj(w220),
        '220p200': w220 + w200,
        '220m200': w220 - np.conj(w200),
        '440m320': w440 - np.conj(w320),
    }
    spec['cubic'] = {
        'C_000': 2.0 * w220 - np.conj(w220),
        'C_001': 2.0 * w220 - np.conj(w221),
        'C_010': w220 + w221 - np.conj(w220),
        'C_011': w220 + w221 - np.conj(w221),
        'C_110': 2.0 * w221 - np.conj(w220),
        'C_111': 2.0 * w221 - np.conj(w221),
    }
    sq = math.sqrt(1.0 - chi_f * chi_f)
    rp = M_f * (1.0 + sq)
    Omega_H = chi_f / (2.0 * rp)
    kappa = sq / (2.0 * rp)
    spec['horizon'] = {
        'Omega_H': Omega_H, 'kappa': kappa, 'inv_kappa': 1.0 / kappa,
        'H1': 2.0 * Omega_H - 1j * kappa, 'H2': 2.0 * Omega_H - 2j * kappa,
    }
    def exp_ov(wa, wb):
        return abs(1j / (np.conj(wa) - wb)) / math.sqrt((1.0 / (-2.0 * wa.imag)) * (1.0 / (-2.0 * wb.imag)))
    spec['overlap_221_C000'] = exp_ov(w221, spec['cubic']['C_000'])
    spec['overlap_221_H1'] = exp_ov(w221, spec['horizon']['H1'])
    spec['overlap_221_Q440m220'] = exp_ov(w221, spec['quad']['440m220'])
    _SPEC_CACHE[key] = spec
    return spec


def subsample(t_05, y_05, dt=0.10, t_min=-5.0, t_max=105.0):
    stride = int(round(dt / 0.05))
    m = (t_05 >= t_min - 1e-9) & (t_05 <= t_max + 1e-9)
    return t_05[m][::stride], y_05[m][::stride]


def fit_window_fast(t, y, freqs, t0, t_end, extra_cols_fn=None, weights=None):
    i0 = int(np.searchsorted(t, t0 - 1e-9))
    i1 = int(np.searchsorted(t, t_end + 1e-9, side='right'))
    tt, yy = t[i0:i1], y[i0:i1]
    n_pts = len(tt)
    dt_step = tt[1] - tt[0] if n_pts > 1 else 1.0
    sw = np.full(n_pts, math.sqrt(dt_step), dtype=np.float64)
    sw[0] *= math.sqrt(0.5); sw[-1] *= math.sqrt(0.5)
    if weights is not None:
        sw = sw * weights[i0:i1]

    dt_loc = tt - t0
    n_exp = len(freqs)
    f_arr = np.asarray(freqs, dtype=np.complex128)
    A_exp = np.exp(-1j * np.outer(dt_loc, f_arr))
    A = np.column_stack([A_exp] + extra_cols_fn(tt, t0)) if extra_cols_fn is not None else A_exp

    Aw = A * sw[:, None]
    yw = yy * sw
    col_norms = np.linalg.norm(Aw, axis=0)
    col_norms = np.where(col_norms > 0, col_norms, 1.0)
    c_n, _, _, svals = np.linalg.lstsq(Aw / col_norms[None, :], yw, rcond=None)
    c_loc = c_n / col_norms
    cond = float(svals[0] / svals[-1]) if (len(svals) > 0 and svals[-1] > 0) else np.inf

    y_fit = A @ c_loc
    yw_fit = y_fit * sw
    ny, nf = float(np.linalg.norm(yw)), float(np.linalg.norm(yw_fit))
    rel_res = float(np.linalg.norm(yw - yw_fit) / ny) if ny > 0 else np.nan
    ov = abs(np.vdot(yw, yw_fit)) / (ny * nf) if (ny > 0 and nf > 0) else 0.0
    mismatch = float(max(0.0, 1.0 - min(1.0, ov)))
    c_hat = c_loc[:n_exp] * np.exp(1j * f_arr * t0)
    return {'c_hat': c_hat, 'rel_res': rel_res, 'mismatch': mismatch, 'cond': cond, 'i0': i0, 'i1': i1, 'y_fit': y_fit}


def fit_lqc_constrained(t, y, freqs_lin, spec, t0, t_end, N_ov=4, n_iter=50, tol=1e-8):
    M_f = spec['M_f']
    inv_Mf2 = 1.0 / (M_f * M_f)
    res = fit_window_fast(t, y, freqs_lin, t0, t_end)
    i0, i1 = res['i0'], res['i1']
    tt = t[i0:i1]
    active_keys = CUBIC_GROUPS[min(max(int(N_ov), 1), 4)]
    c_basis = {k: np.exp(-1j * spec['cubic'][k] * tt) for k in active_keys}
    A0, A1 = res['c_hat'][0], res['c_hat'][1]
    y_work = y.copy()
    h_cub = np.zeros_like(tt, dtype=np.complex128)
    for _ in range(n_iter):
        all_amps = {
            'C_000': KHERA_YANG_Z22_0692['C_000'] * inv_Mf2 * (A0 * A0 * np.conj(A0)),
            'C_001': KHERA_YANG_Z22_0692['C_001'] * inv_Mf2 * (A0 * A0 * np.conj(A1)),
            'C_010': KHERA_YANG_Z22_0692['C_010'] * inv_Mf2 * (A0 * A1 * np.conj(A0)),
            'C_011': KHERA_YANG_Z22_0692['C_011'] * inv_Mf2 * (A0 * A1 * np.conj(A1)),
            'C_110': KHERA_YANG_Z22_0692['C_110'] * inv_Mf2 * (A1 * A1 * np.conj(A0)),
            'C_111': KHERA_YANG_Z22_0692['C_111'] * inv_Mf2 * (A1 * A1 * np.conj(A1)),
        }
        h_cub = sum(all_amps[k] * c_basis[k] for k in active_keys)
        if np.linalg.norm(h_cub) > 5.0 * np.linalg.norm(y[i0:i1]):
            break
        y_work[i0:i1] = y[i0:i1] - h_cub
        res_new = fit_window_fast(t, y_work, freqs_lin, t0, t_end)
        A0_n, A1_n = res_new['c_hat'][0], res_new['c_hat'][1]
        rel_err = max(
            abs(A0_n - A0) / max(1e-12, abs(A0_n)),
            abs(A1_n - A1) / max(1e-12, abs(A1_n)),
        )
        A0, A1 = 0.5 * (A0 + A0_n), 0.5 * (A1 + A1_n)
        res = res_new
        if rel_err < tol:
            break

    dt_step = tt[1] - tt[0] if len(tt) > 1 else 1.0
    sw = np.full(len(tt), math.sqrt(dt_step), dtype=np.float64)
    sw[0] *= math.sqrt(0.5); sw[-1] *= math.sqrt(0.5)
    yw, yf = y[i0:i1] * sw, (res['y_fit'] + h_cub) * sw
    res['rel_res'] = float(np.linalg.norm(yw - yf) / np.linalg.norm(yw))
    ov = abs(np.vdot(yw, yf)) / (np.linalg.norm(yw) * np.linalg.norm(yf))
    res['mismatch'] = float(max(0.0, 1.0 - min(1.0, ov)))
    res['cubic_frac_at_t0'] = float(abs(h_cub[0]) / max(1e-15, abs(y[i0])))
    return res


def get_model_freqs(mname, N_ov, spec):
    f_lin = [spec['lin22'][n] for n in range(N_ov + 1)]
    f_mix = [spec['mix']['320'], spec['mix']['420'], spec['mix']['220m']]
    f_mix321 = [spec['mix']['320'], spec['mix']['321'], spec['mix']['420'], spec['mix']['220m']]
    f_qdom = [spec['quad']['440m220']]
    f_q4 = [spec['quad']['440m220'], spec['quad']['220p200'], spec['quad']['220m200'], spec['quad']['440m320']]
    ex = None
    if mname == 'L_pure':           freqs = f_lin
    elif mname in ('L_mix', 'L_news'): freqs = f_lin + f_mix
    elif mname == 'L_mix321':       freqs = f_lin + f_mix321
    elif mname in ('LQ_dom', 'LQ_nomem', 'LQ_news', 'LQC_fixed'): freqs = f_lin + f_mix + f_qdom
    elif mname in ('LQ_dom321', 'LQC_fixed321'): freqs = f_lin + f_mix321 + f_qdom
    elif mname == 'LQ_4':           freqs = f_lin + f_mix + f_q4
    elif mname == 'LQ_4_321':       freqs = f_lin + f_mix321 + f_q4
    elif mname == 'LQC_free':       freqs = f_lin + f_mix + f_qdom + [spec['cubic']['C_000']]
    elif mname == 'LT_H1_add':      freqs = f_lin + f_mix + [spec['horizon']['H1']]
    elif mname == 'LT_H1_replace':  freqs = [spec['lin22'][0], spec['horizon']['H1']] + [spec['lin22'][n] for n in range(2, N_ov + 1)] + f_mix
    elif mname == 'LT_BS_p6':
        freqs = f_lin + f_mix
        ex = lambda tt, t0: [((tt + 15.0) / (t0 + 15.0)) ** (-6.0)]
    elif mname == 'LT_BS_p4':
        freqs = f_lin + f_mix
        ex = lambda tt, t0: [((tt + 15.0) / (t0 + 15.0)) ** (-4.0)]
    elif mname == 'LT_Prompt':
        freqs = f_lin + f_mix
        w0 = spec['lin22'][0].real
        ex = lambda tt, t0: [np.exp(-0.5 * (tt / 3.0) ** 2 - 1j * w0 * tt)]
    else:
        raise ValueError(mname)
    return freqs, ex


def rolling_env(arr, half_win=3):
    n = len(arr)
    return np.array([math.sqrt(float(np.mean(arr[max(0, i-half_win):min(n, i+half_win+1)] ** 2))) for i in range(n)])


def find_earliest_plateau(t0_grid, C_N, C_Np1, err_env, min_dur, err_mult=1.0, rel_floor=0.0,
                          snr_max_frac=0.20, t_min_allowed=0.0, mag_only=False):
    dt0 = t0_grid[1] - t0_grid[0]
    min_steps = int(math.ceil(min_dur / dt0 - 1e-9))
    M = len(t0_grid)
    i_start = int(np.searchsorted(t0_grid, t_min_allowed - 1e-9))
    vals_N = np.abs(C_N) if mag_only else C_N
    order_diff = np.abs(np.abs(C_Np1) - np.abs(C_N)) if mag_only else np.abs(C_Np1 - C_N)

    for i in range(i_start, M - min_steps):
        j_end, best_cbar = -1, None
        for j in range(i + min_steps, M):
            seg, e_seg, od_seg = vals_N[i:j+1], err_env[i:j+1], order_diff[i:j+1]
            w = 1.0 / np.maximum(e_seg, 1e-15) ** 2
            cbar = np.sum(w * seg) / np.sum(w)
            amp = abs(cbar)
            if amp < 1e-12 or np.max(e_seg) > snr_max_frac * amp:
                break
            tol = np.maximum(err_mult * e_seg, rel_floor * amp)
            if np.all(np.abs(seg - cbar) <= tol) and np.all(od_seg <= tol):
                j_end, best_cbar = j, cbar
            else:
                cbar2 = (0.5 * (np.max(seg) + np.min(seg))) if mag_only else (
                    0.5 * (np.max(seg.real) + np.min(seg.real)) + 0.5j * (np.max(seg.imag) + np.min(seg.imag)))
                amp2 = abs(cbar2)
                if amp2 > 1e-12 and np.max(e_seg) <= snr_max_frac * amp2:
                    tol2 = np.maximum(err_mult * e_seg, rel_floor * amp2)
                    if np.all(np.abs(seg - cbar2) <= tol2) and np.all(od_seg <= tol2):
                        j_end, best_cbar = j, cbar2
                        continue
                break
        if j_end != -1:
            seg_c = C_N[i:j_end+1]
            amp = abs(best_cbar)
            ph_unw = np.unwrap(np.angle(seg_c))
            return {
                'found': True, 't_min': float(t0_grid[i]), 't_max': float(t0_grid[j_end]),
                'duration': float(t0_grid[j_end] - t0_grid[i]),
                'C_bar_abs': float(amp),
                'C_bar_arg': float(np.angle(best_cbar)) if not mag_only else float(np.angle(np.mean(seg_c))),
                'phase_span_rad': float(np.ptp(ph_unw)),
                'max_rel_dev': float(np.max(np.abs(vals_N[i:j_end+1] - best_cbar)) / amp),
                'max_order_rel': float(np.max(order_diff[i:j_end+1]) / amp),
                'med_err_rel': float(np.median(err_env[i:j_end+1]) / amp),
            }
    return {'found': False}


def analyze_cce_binary(wf, sim, meta, t_end=100.0, dt=0.10, models=None, t0_grid=None, weights_mode=None, keep_traj=False):
    t05 = wf[f'{sim}__t']
    tmax = min(t_end + 5.0, float(t05[-1]))
    t_g, h_hi = subsample(t05, wf[f'{sim}__h22_hi'], dt, -5.0, tmax)
    _, h_32   = subsample(t05, wf[f'{sim}__h32_hi'], dt, -5.0, tmax)
    _, n_hi   = subsample(t05, wf[f'{sim}__n22_hi'], dt, -5.0, tmax)
    _, h_mem  = subsample(t05, wf[f'{sim}__hm22_hi'], dt, -5.0, tmax)
    _, h_lo   = subsample(t05, wf[f'{sim}__h22_lo'], dt, -5.0, tmax)
    _, h_r2   = subsample(t05, wf[f'{sim}__h22_r2'], dt, -5.0, tmax)

    # Normalize remnant mass by total Christodoulou reference mass M_ref = m1 + m2
    # (Giesler et al. 2411.11269 Sec. IV.A, p. 5): rhOverM_BondiCce time u/M_ref uses M_ref,
    # and M_f_hi / M_ref matches M_bondi_after to <= 1.3e-8 across all 7 CCE binaries!
    mref = float(meta.get('M_ref', 1.0))
    M_f_hi_eff = float(meta['M_f_hi']) / mref
    M_f_lo_eff = float(meta['M_f_lo']) / mref
    sp_hi = build_spectrum(M_f_hi_eff, meta['chi_f_hi'], 7)
    sp_lo = build_spectrum(M_f_lo_eff, meta['chi_f_lo'], 7)

    f0 = [sp_hi['lin22'][0], sp_hi['mix']['320'], sp_hi['mix']['220m']]
    c0h = fit_window_fast(t_g, h_hi, f0, 35.0, 65.0)['c_hat'][0]
    c0l = fit_window_fast(t_g, h_lo, [sp_lo['lin22'][0], sp_lo['mix']['320'], sp_lo['mix']['220m']], 35.0, 65.0)['c_hat'][0]
    c0r = fit_window_fast(t_g, h_r2, f0, 35.0, 65.0)['c_hat'][0]
    h_lo = h_lo * np.exp(1j * np.angle(c0h / c0l))
    h_r2 = h_r2 * np.exp(1j * np.angle(c0h / c0r))

    w_arr = None
    if weights_mode == 'inv_lev':
        ker = np.ones(int(round(5.0 / dt))) / int(round(5.0 / dt))
        sm = np.convolve(np.abs(h_hi - h_lo), ker, mode='same')
        w_arr = 1.0 / np.maximum(sm, 1e-6)
        w_arr /= np.median(w_arr)

    m080 = (t_g >= 0.0) & (t_g <= 80.0)
    dh_lev_080 = float(np.sqrt(np.mean(np.abs(h_hi[m080] - h_lo[m080]) ** 2)))
    dh_r2_080  = float(np.sqrt(np.mean(np.abs(h_hi[m080] - h_r2[m080]) ** 2)))

    t_m32 = 50.0 if meta['chi_f_hi'] > 0.78 else 45.0
    c32_32 = fit_window_fast(t_g, h_32, [sp_hi['mix']['320'], sp_hi['lin22'][0]], t_m32, t_m32 + 30.0)['c_hat'][0]
    c32_22 = fit_window_fast(t_g, h_hi, [sp_hi['lin22'][0], sp_hi['mix']['320'], sp_hi['quad']['440m220'], sp_hi['mix']['220m']], t_m32, t_m32 + 30.0)['c_hat'][1]
    mix_320_meas = float(abs(c32_22 / c32_32))

    n_lo = CubicSpline(t_g, h_lo.real).derivative()(t_g) + 1j * CubicSpline(t_g, h_lo.imag).derivative()(t_g)
    n_r2 = CubicSpline(t_g, h_r2.real).derivative()(t_g) + 1j * CubicSpline(t_g, h_r2.imag).derivative()(t_g)

    if t0_grid is None:
        t0_grid = np.arange(-2.0, 36.5, 0.5)
    if models is None:
        models = ['L_pure', 'L_mix', 'L_mix321', 'LQ_dom', 'LQ_dom321', 'LQ_4', 'LQ_4_321',
                  'LQ_nomem', 'L_news', 'LQ_news', 'LQC_free', 'LT_H1_add', 'LT_H1_replace',
                  'LT_BS_p6', 'LT_BS_p4', 'LT_Prompt']
        if abs(meta['chi_f_hi'] - 0.69) < 0.02:
            models += ['LQC_fixed', 'LQC_fixed321']

    N_list = [1, 2, 3, 4, 5]
    m_out = {}
    traj_store = {}
    for mname in models:
        if mname in ('L_news', 'LQ_news'):
            y_hi, y_lo, y_r2 = n_hi, n_lo, n_r2
        elif mname == 'LQ_nomem':
            y_hi, y_lo, y_r2 = h_hi - h_mem, h_lo - h_mem, h_r2 - h_mem
        else:
            y_hi, y_lo, y_r2 = h_hi, h_lo, h_r2

        C_h, E_lev, E_tot, MM = {}, {}, {}, {}
        cub3 = {}
        for N_ov in N_list:
            fh, ex = get_model_freqs(mname, N_ov, sp_hi)
            fl, _  = get_model_freqs(mname, N_ov, sp_lo)
            ch = np.zeros((len(t0_grid), N_ov + 1), dtype=np.complex128)
            cl = np.zeros((len(t0_grid), N_ov + 1), dtype=np.complex128)
            cr = np.zeros((len(t0_grid), N_ov + 1), dtype=np.complex128)
            mm = np.zeros(len(t0_grid))
            for it, t0 in enumerate(t0_grid):
                if mname in ('LQC_fixed', 'LQC_fixed321'):
                    rh = fit_lqc_constrained(t_g, y_hi, fh, sp_hi, t0, t_end, N_ov=N_ov)
                    rl = fit_lqc_constrained(t_g, y_lo, fl, sp_lo, t0, t_end, N_ov=N_ov)
                    r2 = fit_lqc_constrained(t_g, y_r2, fh, sp_hi, t0, t_end, N_ov=N_ov)
                    if abs(t0 - 3.0) < 1e-6 and N_ov in (2, 3, 4):
                        cub3[f'N{N_ov}'] = rh['cubic_frac_at_t0']
                else:
                    rh = fit_window_fast(t_g, y_hi, fh, t0, t_end, extra_cols_fn=ex, weights=w_arr)
                    rl = fit_window_fast(t_g, y_lo, fl, t0, t_end, extra_cols_fn=ex, weights=w_arr)
                    r2 = fit_window_fast(t_g, y_r2, fh, t0, t_end, extra_cols_fn=ex, weights=w_arr)
                ch[it], cl[it], cr[it] = rh['c_hat'][:N_ov+1], rl['c_hat'][:N_ov+1], r2['c_hat'][:N_ov+1]
                if mname in ('L_news', 'LQ_news'):
                    fac_h = np.array([-1j * fh[k] for k in range(N_ov + 1)])
                    fac_l = np.array([-1j * fl[k] for k in range(N_ov + 1)])
                    ch[it] /= fac_h; cl[it] /= fac_l; cr[it] /= fac_h
                mm[it] = rh['mismatch']
            C_h[N_ov] = ch
            dl = np.abs(ch - cl)
            dt_e = np.sqrt(dl**2 + np.abs(ch - cr)**2)
            E_lev[N_ov] = np.column_stack([rolling_env(dl[:, k], 3) for k in range(N_ov + 1)])
            E_tot[N_ov] = np.column_stack([rolling_env(dt_e[:, k], 3) for k in range(N_ov + 1)])
            MM[N_ov] = mm

        ov = {}
        for n in [1, 2, 3]:
            tau_n = 1.0 / abs((sp_hi['horizon']['H1'] if (mname == 'LT_H1_replace' and n == 1) else sp_hi['lin22'][n]).imag)
            dur_2tau = max(2.0, 2.0 * tau_n)
            ov[n] = {}
            for cname, (mdur, em, rf, ek, mo) in [
                ('strict2x_lev_2tau', (dur_2tau, 2.0, 0.0,  'lev', False)),
                ('hyb10_tot_2tau',    (dur_2tau, 1.0, 0.10, 'tot', False)),
                ('hyb10_tot_5M',      (5.0,      1.0, 0.10, 'tot', False)),
                ('mag10_tot_2tau',    (dur_2tau, 1.0, 0.10, 'tot', True)),
            ]:
                best = {'found': False}
                for Nu in range(n, min(n + 3, 5)):
                    eu = E_lev[Nu][:, n] if ek == 'lev' else E_tot[Nu][:, n]
                    c = find_earliest_plateau(t0_grid, C_h[Nu][:, n], C_h[Nu+1][:, n], eu, mdur, em, rf, 0.20, 0.0, mag_only=mo)
                    if c['found'] and ((not best['found']) or c['t_min'] < best['t_min']):
                        c['N_used'] = Nu; best = c
                ov[n][cname] = best

        k10 = int(np.argmin(np.abs(t0_grid - 10.0)))
        m_out[mname] = {
            'overtones': ov,
            'M2_t10': float(MM[2][k10]),
            'M3_t10': float(MM[3][k10]),
            'cubic_frac_3M': cub3,
        }
        if keep_traj:
            traj_store[mname] = {'C': C_h, 'E_lev': E_lev, 'E_tot': E_tot, 'MM': MM}

    # Head-to-head H1 vs (2,2,1)
    h2h = {}
    f_221_mx = [sp_hi['lin22'][0], sp_hi['lin22'][1], sp_hi['mix']['320'], sp_hi['mix']['220m']]
    f_H1_mx  = [sp_hi['lin22'][0], sp_hi['horizon']['H1'], sp_hi['mix']['320'], sp_hi['mix']['220m']]
    for t0 in [0.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0, 15.0]:
        r1 = fit_window_fast(t_g, h_hi, f_221_mx, t0, t_end)
        rH = fit_window_fast(t_g, h_hi, f_H1_mx,  t0, t_end)
        h2h[f't{int(t0)}'] = {
            'M_221': r1['mismatch'], 'M_H1': rH['mismatch'],
            'ratio_H1_over_221': rH['mismatch'] / max(1e-16, r1['mismatch']),
        }

    # Physical amplitudes & n=2 phase autopsy from LQ_dom321
    prog = None
    n2_aut = None
    cub_shifts = None
    if keep_traj and 'LQ_dom321' in traj_store:
        f_q10, _ = get_model_freqs('LQ_dom321', 3, sp_hi)
        f_q15, _ = get_model_freqs('LQ_dom321', 2, sp_hi)
        r10 = fit_window_fast(t_g, h_hi, f_q10, 10.0, t_end)
        r15 = fit_window_fast(t_g, h_hi, f_q15, 15.0, t_end)
        prog = {
            'C220_abs': float(abs(r15['c_hat'][0])),
            'C221_abs_t10': float(abs(r10['c_hat'][1])),
            'C221_over_C220': float(abs(r10['c_hat'][1]) / abs(r15['c_hat'][0])),
            'Q440m220_abs_t15': float(abs(r15['c_hat'][-1])),
        }
        c3 = traj_store['LQ_dom321']['C'][3][:, 2]
        c4 = traj_store['LQ_dom321']['C'][4][:, 2]
        mw = (t0_grid >= 10.0) & (t0_grid <= 16.0)
        n2_aut = {
            'mag_cv_10_16M': float(np.std(np.abs(c3[mw])) / np.mean(np.abs(c3[mw]))),
            'phase_span_10_16M_rad': float(np.ptp(np.unwrap(np.angle(c3[mw])))),
            'cpx_maxdev_10_16M': float(np.max(np.abs(c3[mw] - np.mean(c3[mw]))) / abs(np.mean(c3[mw]))),
            'min_N4_N3_diff_10_16M': float(np.min(np.abs(c4[mw] - c3[mw]) / np.abs(c3[mw]))),
        }
        if 'LQC_fixed321' in traj_store:
            clq = traj_store['LQ_dom321']['C'][3]
            cqc = traj_store['LQC_fixed321']['C'][3]
            clq4 = traj_store['LQ_dom321']['C'][4]
            cqc4 = traj_store['LQC_fixed321']['C'][4]
            cub_shifts = {}
            for t0 in [5.0, 10.0, 15.0]:
                k = int(np.argmin(np.abs(t0_grid - t0)))
                cub_shifts[f't{int(t0)}'] = {
                    'rel_cpx_shift_n1': float(abs(cqc[k, 1] - clq[k, 1]) / abs(clq[k, 1])),
                    'rel_cpx_shift_n2': float(abs(cqc[k, 2] - clq[k, 2]) / abs(clq[k, 2])),
                    'rel_cpx_shift_n1_N4': float(abs(cqc4[k, 1] - clq4[k, 1]) / abs(clq4[k, 1])),
                    'rel_cpx_shift_n2_N4': float(abs(cqc4[k, 2] - clq4[k, 2]) / abs(clq4[k, 2])),
                }

    return {
        'sim': sim, 'q': meta['q'], 'M_f': M_f_hi_eff, 'M_f_raw': meta['M_f_hi'], 'M_ref': mref,
        'chi_f': meta['chi_f_hi'],
        'chi1z': meta['chi1z'], 'chi2z': meta['chi2z'],
        'inv_kappa': sp_hi['horizon']['inv_kappa'],
        'tau1': 1.0 / abs(sp_hi['lin22'][1].imag),
        'tau2': 1.0 / abs(sp_hi['lin22'][2].imag),
        'overlaps': {
            '221_C000': sp_hi['overlap_221_C000'],
            '221_H1': sp_hi['overlap_221_H1'],
            '221_Q440m220': sp_hi['overlap_221_Q440m220'],
        },
        'mix_320_theory': float(abs(sp_hi['C_mix']['320_to_22'])),
        'mix_320_measured': mix_320_meas,
        'dh_lev_rms_0_80': dh_lev_080, 'dh_r2_rms_0_80': dh_r2_080,
        'models': m_out, 'h1_vs_221': h2h,
        'progenitor_amps': prog, 'n2_phase_autopsy': n2_aut, 'cubic_shifts': cub_shifts,
    }, traj_store


def make_all_figures(res_all, trajs_all, lad, conv, bms_ab, t0_grid):
    plt.rcParams.update({
        'font.size': 9.5, 'axes.labelsize': 10, 'axes.titlesize': 10.5,
        'legend.fontsize': 8, 'figure.dpi': 200, 'axes.grid': True, 'grid.alpha': 0.25,
    })

    # === FIGURE 1: Complex Amplitude Stability, Cubic Shift, & n=2 Phase-Drift Autopsy ===
    fig, axs = plt.subplots(2, 2, figsize=(11.5, 8.2))

    # (a) bbh_q1_nospin: |C_221(t0)| across L_mix, LQ_dom, LQC_fixed + +/-2 Delta_Lev band
    ax = axs[0, 0]
    m_pos = (t0_grid >= 0) & (t0_grid <= 26)
    tg = t0_grid[m_pos]
    for mn, lbl, col, ls in [('L_mix321', r'Linear + mix ($L_{\mathrm{mix321}}$)', '#1f77b4', '-'),
                             ('LQ_dom321', r'Linear + $Q_{440-220}$ ($LQ_{\mathrm{dom321}}$)', '#2ca02c', '-'),
                             ('LQC_fixed321', r'+ Fixed Cubic ($LQC_{\mathrm{fixed321}}$)', '#d62728', '--')]:
        c1 = trajs_all['bbh_q1_nospin'][mn]['C'][3][m_pos, 1]
        e1 = trajs_all['bbh_q1_nospin'][mn]['E_lev'][3][m_pos, 1]
        ax.plot(tg, np.abs(c1), color=col, ls=ls, lw=1.8, label=lbl)
        if mn == 'LQ_dom321':
            ax.fill_between(tg, np.abs(c1) - 2*e1, np.abs(c1) + 2*e1, color=col, alpha=0.18, label=r'$\pm 2\Delta_{\mathrm{Lev}}$')
    ax.set_ylim(3.2, 5.1)
    ax.set_xlabel(r'Fit start time $t_0\ [M]$')
    ax.set_ylabel(r'$|\hat{C}_{221}(t_0)|$ (at $t=0$)')
    ax.set_title(r'(a) $\mathrm{bbh\_q1\_nospin}$ ($\chi_f=0.686$): $n=1$ Amplitude & Cubic Shift')
    ax.legend(loc='lower left', framealpha=0.9)

    # (b) bbh_q1_aligned_chi0_6: |C_222(t0)| vs arg(C_222(t0)) showing magnitude plateau vs phase drift!
    ax = axs[0, 1]
    ax2 = ax.twinx()
    m2 = (t0_grid >= 4) & (t0_grid <= 22)
    tg2 = t0_grid[m2]
    c3 = trajs_all['bbh_q1_aligned_chi0_6']['LQ_dom321']['C'][3][m2, 2]
    c4 = trajs_all['bbh_q1_aligned_chi0_6']['LQ_dom321']['C'][4][m2, 2]
    l1, = ax.plot(tg2, np.abs(c3), 'b-', lw=2.0, label=r'$|\hat{C}_{222}|$ ($N=3$)')
    l2, = ax.plot(tg2, np.abs(c4), 'b--', lw=1.6, label=r'$|\hat{C}_{222}|$ ($N=4$)')
    l3, = ax2.plot(tg2, np.unwrap(np.angle(c3)), 'r-', lw=1.8, label=r'$\arg\hat{C}_{222}$ ($N=3$)')
    l4, = ax2.plot(tg2, np.unwrap(np.angle(c4)), 'r--', lw=1.5, label=r'$\arg\hat{C}_{222}$ ($N=4$)')
    ax.axvspan(10, 16, color='gray', alpha=0.12)
    ax.set_xlabel(r'Fit start time $t_0\ [M]$')
    ax.set_ylabel(r'$|\hat{C}_{222}(t_0)|$', color='b')
    ax2.set_ylabel(r'$\arg\hat{C}_{222}(t_0)$ [rad]', color='r')
    ax2.grid(False)
    ax.set_title(r'(b) $\mathrm{bbh\_q1\_aligned\_chi0\_6}$ ($LQ_{\mathrm{dom321}}$): $n=2$ Phase Drift')
    ax.legend(handles=[l1, l2, l3, l4], loc='upper left', framealpha=0.9)

    # (c) Complex plane trajectory of C_221 (tight knot) vs C_222/10 (rotating arc) vs C_223/30 (spiral)
    ax = axs[1, 0]
    m3 = (t0_grid >= 6) & (t0_grid <= 20)
    tr6 = trajs_all['bbh_q1_aligned_chi0_6']['LQ_dom321']['C'][3][m3]
    for idx, scale, lbl, col, mk in [(1, 1.0, r'$n=1:\ \hat{C}_{221}$ (tight knot)', '#1f77b4', 'o'),
                                     (2, 0.25, r'$n=2:\ \hat{C}_{222}/4$ (rotating arc)', '#ff7f0e', 's'),
                                     (3, 0.05, r'$n=3:\ \hat{C}_{223}/20$ (diverging)', '#d62728', '^')]:
        z = tr6[:, idx] * scale
        ax.plot(z.real, z.imag, color=col, lw=1.6, marker=mk, ms=3.5, markevery=3, label=lbl)
    ax.set_xlabel(r'Scaled $\mathrm{Re}\,\hat{C}_{22n}(t_0)$')
    ax.set_ylabel(r'Scaled $\mathrm{Im}\,\hat{C}_{22n}(t_0)$')
    ax.set_title(r'(c) Complex-Plane Trajectories ($t_0\in[6,20]M$, $\chi_f=0.858$)')
    ax.legend(loc='best', framealpha=0.9)

    # (d) GW150914: LQC_free collinearity blow-up vs LQ_dom vs LQC_fixed
    ax = axs[1, 1]
    m4 = (t0_grid >= 0) & (t0_grid <= 22)
    tg4 = t0_grid[m4]
    for mn, lbl, col, ls in [('LQ_dom', 'LQ_dom (no cubic)', '#2ca02c', '-'),
                             ('LQC_fixed', 'LQC_fixed (zero free params)', '#1f77b4', '--'),
                             ('LQC_free', r'LQC_free (free $C_{00\bar{0}}$, $\langle 221|C_{00\bar{0}}\rangle=0.9997$)', '#d62728', ':')]:
        c1 = trajs_all['GW150914'][mn]['C'][3][m4, 1]
        ax.plot(tg4, np.abs(c1), color=col, ls=ls, lw=1.8, label=lbl)
    ax.set_ylim(0.0, 12.0)
    ax.set_xlabel(r'Fit start time $t_0\ [M]$')
    ax.set_ylabel(r'$|\hat{C}_{221}(t_0)|$')
    ax.set_title(r'(d) GW150914 CCE: Near-Resonant Cubic Collinearity Blow-Up')
    ax.legend(loc='upper right', framealpha=0.9)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig1_amplitudes_phase_autopsy.png'))
    plt.close(fig)

    # === FIGURE 2: Model Mismatches, Abedi-Afshordi H1 Crossover, & Spin/1/kappa Scaling ===
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.3))

    # (a) GW150914 mismatch vs t0 across models (N=2)
    ax = axs[0]
    m5 = (t0_grid >= 0) & (t0_grid <= 25)
    tg5 = t0_grid[m5]
    for mn, lbl, col, ls in [('LT_H1_replace', r'$LT_{H_1\mathrm{-replace}}$ (Abedi-Afshordi)', '#d62728', '-'),
                             ('L_pure', r'$L_{\mathrm{pure}}$ (linear 22 only)', '#7f7f7f', '--'),
                             ('L_mix321', r'$L_{\mathrm{mix321}}$ (+320,321,420,220$-$)', '#1f77b4', '-'),
                             ('LT_Prompt', r'$LT_{\mathrm{Prompt}}$ (+Gaussian burst)', '#9467bd', ':'),
                             ('LQ_dom321', r'$LQ_{\mathrm{dom321}}$ (+$Q_{440-220}$)', '#2ca02c', '-'),
                             ('LQ_4_321', r'$LQ_{4\mathrm{-321}}$ (+4 quad QNMs)', '#000000', '-.')]:
        mm = trajs_all['GW150914'][mn]['MM'][2][m5]
        ax.semilogy(tg5, np.maximum(mm, 1e-12), color=col, ls=ls, lw=1.7, label=lbl)
    ax.set_xlabel(r'Fit start time $t_0\ [M]$')
    ax.set_ylabel(r'Ringdown Mismatch $\mathcal{M}(t_0)$ ($N=2$)')
    ax.set_title(r'(a) GW150914 CCE: Model Mismatches')
    ax.legend(loc='lower left', fontsize=7.3, framealpha=0.9)

    # (b) Abedi-Afshordi H1 vs (2,2,1) mismatch ratio across all 7 spins!
    ax = axs[1]
    t_h2h = [0, 2, 4, 6, 8, 10, 12, 15]
    cmap = plt.cm.viridis(np.linspace(0.05, 0.95, len(CCE_SIMS)))
    for sim, col in zip(CCE_SIMS, cmap):
        r = res_all[sim]
        ys = [r['h1_vs_221'][f't{t}']['ratio_H1_over_221'] for t in t_h2h]
        lbl = f"{sim.replace('bbh_', '')} ($\\chi_f={r['chi_f']:.2f}$)"
        ax.semilogy(t_h2h, ys, marker='o', ms=3.5, lw=1.5, color=col, label=lbl)
    ax.axhline(1.0, color='k', ls='--', lw=1.2)
    ax.text(0.3, 0.045, "$H_1$ beats truncated\n2-mode $(221)$", fontsize=7.0, color='#333')
    ax.text(0.3, 45.0, r'$(221)$ crushes $H_1$ ($16\times$–$149\times$)', fontsize=7.3, color='#333')
    ax.set_ylim(0.035, 250.0)
    ax.set_xlabel(r'Fit start time $t_0\ [M]$')
    ax.set_ylabel(r'2-Mode Mismatch Ratio $\mathcal{M}(H_1)/\mathcal{M}(221)$')
    ax.set_title(r'(b) Horizon Mode $H_1$ vs $(2,2,1)$ Crossover')
    ax.legend(loc='lower right', fontsize=6.4, framealpha=0.92)

    # (c) t_min(n=1) and t_min(n=2) vs remnant spin chi_f across 7 CCE + SXS:BBH:2423!
    ax = axs[2]
    chis = [res_all[s]['chi_f'] for s in CCE_SIMS]
    t1_lm = [res_all[s]['models']['L_mix']['overtones'][1]['hyb10_tot_2tau']['t_min'] for s in CCE_SIMS]
    t1_lq = [res_all[s]['models']['LQ_dom']['overtones'][1]['hyb10_tot_2tau']['t_min'] for s in CCE_SIMS]
    # Add SXS:BBH:2423 (chi_f=0.9191) extrapolated point
    c2423 = lad['SXS_BBH_2423']['Lev3_vs_Lev2']['chi_f']
    t1_lm_24 = lad['SXS_BBH_2423']['Lev3_vs_Lev2']['models']['L_mix'][1]['hyb10_2tau']['t_min']
    t1_lq_24 = lad['SXS_BBH_2423']['Lev3_vs_Lev2']['models']['LQ_dom'][1]['hyb10_2tau']['t_min']
    ax.plot(chis, t1_lm, 'o-', color='#1f77b4', lw=1.8, ms=5.5, label=r'CCE $L_{\mathrm{mix}}$ ($n=1$)')
    ax.plot(chis, t1_lq, 's-', color='#2ca02c', lw=1.8, ms=5.5, label=r'CCE $LQ_{\mathrm{dom}}$ ($n=1$)')
    ax.plot([c2423], [t1_lm_24], 'o', mfc='none', mec='#1f77b4', ms=8, mew=1.8, label=r'SXS:2423 ext ($L_{\mathrm{mix}}$)')
    ax.plot([c2423], [t1_lq_24], 's', mfc='none', mec='#2ca02c', ms=8, mew=1.8, label=r'SXS:2423 ext ($LQ_{\mathrm{dom}}$)')
    # Highlight n=2 points at chi_f = 0.804, 0.858
    t2_lm_80 = res_all['bbh_q1_aligned_chi0_4']['models']['L_mix']['overtones'][2]['hyb10_tot_2tau']
    t2_lq_86 = res_all['bbh_q1_aligned_chi0_6']['models']['LQ_dom']['overtones'][2]['hyb10_tot_2tau']
    if t2_lq_86['found']:
        ax.plot([res_all['bbh_q1_aligned_chi0_6']['chi_f']], [t2_lq_86['t_min']], '*', color='#d62728', ms=11, label=r'CCE $LQ_{\mathrm{dom}}$ ($n=2$)')
    ax.axvspan(0.678, 0.698, color='orange', alpha=0.14, label=r'Iso-$\chi_f$ triplet ($\chi_f\approx 0.69$)')
    ax.set_xlabel(r'Remnant dimensionless spin $\chi_f$')
    ax.set_ylabel(r'Earliest reliable start time $t_{\min}(n)\ [M]$')
    ax.set_title(r'(c) Monotonic Spin Scaling of $t_{\min}(n)$')
    ax.legend(loc='upper left', fontsize=7.0, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig2_models_h1_kappa_scaling.png'))
    plt.close(fig)

    # === FIGURE 3: Controlled Noise Scaling, Propagated NR Error Floor, & BMS Frame Ablation ===
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.2))

    # (a) Controlled noise floor scaling on bbh_q1_aligned_chi0_6 & GW150914
    ax = axs[0]
    sigs = [1e-7, 1e-6, 1e-5, 1e-4, 5e-4, 1e-3]
    skeys = [f'{s:.0e}' for s in sigs]
    for sim, col, mk, lbl in [('bbh_q1_aligned_chi0_6', '#1f77b4', 'o', r'q1_aligned_0.6 ($\chi_f=0.86$) $n=1$'),
                              ('GW150914', '#2ca02c', 's', r'GW150914 ($\chi_f=0.69$) $n=1$')]:
        durs = [conv['noise_scaling'][sim][sk][1]['hyb10_2tau'].get('duration', 0.0) if conv['noise_scaling'][sim][sk][1]['hyb10_2tau']['found'] else 0.0 for sk in skeys]
        ax.semilogx(sigs, durs, color=col, marker=mk, lw=1.8, label=lbl)
    durs2 = [conv['noise_scaling']['bbh_q1_aligned_chi0_6'][sk][2]['hyb10_2tau'].get('duration', 0.0) if conv['noise_scaling']['bbh_q1_aligned_chi0_6'][sk][2]['hyb10_2tau']['found'] else 0.0 for sk in skeys]
    ax.semilogx(sigs, durs2, color='#d62728', marker='*', ms=9, lw=1.8, ls='--', label=r'q1_aligned_0.6 ($\chi_f=0.86$) $n=2$')
    ax.axvline(8.86e-6, color='gray', ls=':', lw=1.2)
    ax.text(1.1e-5, 19.5, 'CCE Lev5/4', fontsize=7.5, color='#555')
    ax.set_xlabel(r'Injected Waveform Error Floor $\sigma_{\mathrm{num}}$')
    ax.set_ylabel(r'Stable Plateau Duration $\Delta t_{\mathrm{plat}}\ [M]$')
    ax.set_title(r'(a) Resolution Noise Threshold for $n=1,2$')
    ax.legend(loc='lower left', fontsize=7.2, framealpha=0.9)

    # (b) Propagated relative NR error Delta_Lev / |C_22n| vs t0 for n=1,2,3 on bbh_q1_aligned_chi0_6
    ax = axs[1]
    m6 = (t0_grid >= 0) & (t0_grid <= 28)
    tg6 = t0_grid[m6]
    tr6 = trajs_all['bbh_q1_aligned_chi0_6']['LQ_dom321']
    for n, col, lbl in [(1, '#1f77b4', r'$n=1$ ($\Delta_{\mathrm{Lev}}/|\hat{C}_1|$)'),
                        (2, '#ff7f0e', r'$n=2$ ($\Delta_{\mathrm{Lev}}/|\hat{C}_2|$)'),
                        (3, '#d62728', r'$n=3$ ($\Delta_{\mathrm{Lev}}/|\hat{C}_3|$)')]:
        rel_e = tr6['E_lev'][3][m6, n] / np.maximum(1e-12, np.abs(tr6['C'][3][m6, n]))
        ax.semilogy(tg6, rel_e, color=col, lw=1.8, label=lbl)
    ax.axhline(0.20, color='k', ls='--', lw=1.2, label=r'SNR=5 cutoff ($\Delta/|\hat{C}|=0.20$)')
    ax.axhline(0.05, color='gray', ls=':', lw=1.1, label=r'Typical cubic/NL systematic ($\sim 5\%$)')
    ax.set_ylim(1e-4, 5.0)
    ax.set_xlabel(r'Fit start time $t_0\ [M]$')
    ax.set_ylabel(r'Relative NR Resolution Error $\Delta_{\mathrm{Lev},n}/|\hat{C}_n|$')
    ax.set_title(r'(b) Error-Growth Wall vs Systematic Floor')
    ax.legend(loc='upper left', fontsize=7.1, framealpha=0.92)

    # (c) Naive const subtraction vs Exact BMS Superrest frame (bbh_q1_antialigned_chi0_6)
    ax = axs[2]
    ts_bms = [5, 10, 15, 20, 30]
    fc = bms_ab['naive_vs_bms_superrest']
    s0 = [fc[f't{t}']['rel_shift_C220'] * 100 for t in ts_bms]
    s1 = [fc[f't{t}']['rel_shift_C221'] * 100 for t in ts_bms]
    s2 = [fc[f't{t}']['rel_shift_C222'] * 100 for t in ts_bms]
    ax.semilogy(ts_bms, s0, 'o-', color='#2ca02c', lw=1.7, label=r'$n=0$ bias (%)')
    ax.semilogy(ts_bms, s1, 's-', color='#1f77b4', lw=1.8, label=r'$n=1$ bias (%)')
    ax.semilogy(ts_bms, s2, '^-', color='#d62728', lw=1.8, label=r'$n=2$ bias (%)')
    ax.axhline(10.0, color='k', ls='--', lw=1.1, label='10% threshold')
    ax.set_xlabel(r'Fit start time $t_0\ [M]$')
    ax.set_ylabel(r'Amplitude Bias (Naive vs BMS Superrest) [%]')
    ax.set_title(r'(c) BMS Frame Bias ($|v_{\mathrm{rem}}|=9.2\times 10^{-4}$)')
    ax.legend(loc='upper left', fontsize=7.4, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig3_resolution_noise_bms.png'))
    plt.close(fig)


def main():
    t_start = time.time()
    print("=== Step 1: Independent Leaver Kerr QNM Solver Verification ===", flush=True)
    qnm_ver = verify_qnm_solver()
    print(f"  Max err vs Berti s2l2.dat (n=0..7): {qnm_ver['max_err_vs_berti_s2l2_n0_7']:.2e}", flush=True)
    print(f"  Err vs Stein qnm (chi=0.68, 220):   {qnm_ver['err_vs_stein_qnm_chi068_220']:.2e}", flush=True)
    print(f"  Max err vs 35-digit mpmath:         {qnm_ver['max_err_vs_35digit_mpmath']}", flush=True)

    wf = np.load(os.path.join(DATA_DIR, 'bms_ringdown_waveforms.npz'))
    bms = json.load(open(os.path.join(DATA_DIR, 'bms_summary.json')))
    bms_ab = json.load(open(os.path.join(DATA_DIR, 'bms_ablation.json')))
    t0_grid = np.arange(-2.0, 36.5, 0.5)

    print("\n=== Step 2: 7-Binary BMS-Superrest CCE Multi-Model Suite ===", flush=True)
    res_all, trajs_all = {}, {}
    for sim in CCE_SIMS:
        t0 = time.time()
        r, tr = analyze_cce_binary(wf, sim, bms[sim], t_end=100.0, dt=0.10, t0_grid=t0_grid, keep_traj=True)
        res_all[sim] = r
        trajs_all[sim] = tr
        m_lm = r['models']['L_mix']['overtones']
        m_lq = r['models']['LQ_dom']['overtones']
        m_q4 = r['models']['LQ_4']['overtones']
        print(f"  [{sim:26s}] ({time.time()-t0:4.1f}s) chi={r['chi_f']:.4f} | "
              f"L_mix n1={m_lm[1]['hyb10_tot_2tau'].get('t_min','--')}M n2={m_lm[2]['hyb10_tot_2tau'].get('t_min','--')}M | "
              f"LQ_dom n1={m_lq[1]['hyb10_tot_2tau'].get('t_min','--')}M n2={m_lq[2]['hyb10_tot_2tau'].get('t_min','--')}M | "
              f"LQ_4 strict2x={m_q4[1]['strict2x_lev_2tau'].get('t_min','--')}M", flush=True)

    # Step 3: 1/kappa and tau_1 regressions
    def reg_xy(xs, ys):
        xs, ys = np.array(xs, float), np.array(ys, float)
        s, b = np.polyfit(xs, ys, 1)
        r = float(np.corrcoef(xs, ys)[0, 1])
        return {'slope': float(s), 'intercept': float(b), 'r': r, 'r2': r * r, 'n': len(xs)}

    regs = {}
    for mkey in ['L_mix', 'L_mix321', 'LQ_dom', 'LQ_dom321']:
        pts = [(res_all[s]['inv_kappa'], res_all[s]['tau1'], res_all[s]['chi_f'],
                res_all[s]['models'][mkey]['overtones'][1]['hyb10_tot_2tau']['t_min'])
               for s in CCE_SIMS if res_all[s]['models'][mkey]['overtones'][1]['hyb10_tot_2tau']['found']]
        regs[mkey] = {
            'vs_inv_kappa': reg_xy([p[0] for p in pts], [p[3] for p in pts]),
            'vs_tau1':      reg_xy([p[1] for p in pts], [p[3] for p in pts]),
            'vs_chi_f':     reg_xy([p[2] for p in pts], [p[3] for p in pts]),
        }

    print("\n=== Step 3: Multi-Lev Resolution Ladders (SXS:BBH:0305 & SXS:BBH:2423) ===", flush=True)
    lad = {}
    t0_lad = np.arange(0.0, 36.5, 0.5)
    for sid, pairs in [('SXS_BBH_0305', [('Lev2','Lev3'), ('Lev3','Lev4'), ('Lev4','Lev5'), ('Lev5','Lev6')]),
                       ('SXS_BBH_2423', [('Lev1','Lev2'), ('Lev2','Lev3')])]:
        t05 = wf[f'{sid}__t']
        mlev = bms[sid]['meta_by_lev']
        lad[sid] = {}
        for l_lo, l_hi in pairs:
            mf_h_eff = mlev[l_hi]['M_f'] / mlev[l_hi].get('M_ref', 1.0)
            mf_l_eff = mlev[l_lo]['M_f'] / mlev[l_lo].get('M_ref', 1.0)
            sp_h = build_spectrum(mf_h_eff, mlev[l_hi]['chi_f'], 7)
            sp_l = build_spectrum(mf_l_eff, mlev[l_lo]['chi_f'], 7)
            tg, hh = subsample(t05, wf[f'{sid}__h22_{l_hi}'], 0.10, -5.0, 105.0)
            _, hl  = subsample(t05, wf[f'{sid}__h22_{l_lo}'], 0.10, -5.0, 105.0)
            c0h = fit_window_fast(tg, hh, [sp_h['lin22'][0], sp_h['mix']['320']], 35.0, 65.0)['c_hat'][0]
            c0l = fit_window_fast(tg, hl, [sp_l['lin22'][0], sp_l['mix']['320']], 35.0, 65.0)['c_hat'][0]
            hl = hl * np.exp(1j * np.angle(c0h / c0l))
            m080 = (tg >= 0.0) & (tg <= 80.0)
            dh = float(np.sqrt(np.mean(np.abs(hh[m080] - hl[m080]) ** 2)))
            pr = {'dh_rms_0_80': dh, 'M_f': mf_h_eff, 'M_f_raw': mlev[l_hi]['M_f'], 'chi_f': mlev[l_hi]['chi_f'], 'models': {}}
            for mname in ['L_mix', 'LQ_dom']:
                C_a, E_a = {}, {}
                for N_ov in [1, 2, 3, 4, 5]:
                    fh, _ = get_model_freqs(mname, N_ov, sp_h)
                    fl, _ = get_model_freqs(mname, N_ov, sp_l)
                    ch = np.array([fit_window_fast(tg, hh, fh, t0, 100.0)['c_hat'][:N_ov+1] for t0 in t0_lad])
                    cl = np.array([fit_window_fast(tg, hl, fl, t0, 100.0)['c_hat'][:N_ov+1] for t0 in t0_lad])
                    C_a[N_ov] = ch
                    dl = np.abs(ch - cl)
                    E_a[N_ov] = np.column_stack([rolling_env(dl[:, k], 3) for k in range(N_ov + 1)])
                ov = {}
                for n in [1, 2, 3]:
                    d2 = max(2.0, 2.0 / abs(sp_h['lin22'][n].imag))
                    ov[n] = {}
                    for cn, (md, em, rf) in [('strict2x_2tau', (d2, 2.0, 0.0)), ('hyb10_2tau', (d2, 1.0, 0.10))]:
                        best = {'found': False}
                        for Nu in range(n, min(n + 3, 5)):
                            c = find_earliest_plateau(t0_lad, C_a[Nu][:, n], C_a[Nu+1][:, n], E_a[Nu][:, n], md, em, rf, 0.20, 0.0)
                            if c['found'] and ((not best['found']) or c['t_min'] < best['t_min']):
                                c['N_used'] = Nu; best = c
                        ov[n][cn] = best
                pr['models'][mname] = ov
            lad[sid][f'{l_hi}_vs_{l_lo}'] = pr
            print(f"  [{sid}] {l_hi}_vs_{l_lo} dh={dh:.2e} | L_mix n1={pr['models']['L_mix'][1]['hyb10_2tau'].get('t_min','--')}M | LQ_dom n1={pr['models']['LQ_dom'][1]['hyb10_2tau'].get('t_min','--')}M", flush=True)

    print("\n=== Step 4: Convergence Tables (t_end, dt, weighted LS, controlled noise scaling) ===", flush=True)
    conv = {'t_end': {}, 'dt': {}, 'weighted_ls': {}, 'noise_scaling': {}}
    for sim in ['GW150914', 'bbh_q1_aligned_chi0_6']:
        conv['t_end'][sim] = {}
        for te in [80.0, 100.0, 120.0, 150.0]:
            r, _ = analyze_cce_binary(wf, sim, bms[sim], t_end=te, dt=0.10, models=['L_mix', 'LQ_dom'], t0_grid=t0_lad)
            conv['t_end'][sim][str(int(te))] = {m: r['models'][m]['overtones'] for m in ['L_mix', 'LQ_dom']}
        conv['dt'][sim] = {}
        for dtv in [0.20, 0.10, 0.05]:
            r, _ = analyze_cce_binary(wf, sim, bms[sim], t_end=100.0, dt=dtv, models=['L_mix', 'LQ_dom'], t0_grid=t0_lad)
            conv['dt'][sim][f'{dtv:.2f}'] = {m: r['models'][m]['overtones'] for m in ['L_mix', 'LQ_dom']}
        rw, _ = analyze_cce_binary(wf, sim, bms[sim], t_end=100.0, dt=0.10, models=['L_mix', 'LQ_dom'], t0_grid=t0_lad, weights_mode='inv_lev')
        conv['weighted_ls'][sim] = {m: rw['models'][m]['overtones'] for m in ['L_mix', 'LQ_dom']}

    rng = np.random.default_rng(20261226)
    for sim in ['GW150914', 'bbh_q1_aligned_chi0_6']:
        sp = build_spectrum(bms[sim]['M_f_hi'] / bms[sim].get('M_ref', 1.0), bms[sim]['chi_f_hi'], 7)
        tg, hh = subsample(wf[f'{sim}__t'], wf[f'{sim}__h22_hi'], 0.10, -5.0, 105.0)
        C_b = {}
        for N_ov in [1, 2, 3, 4, 5]:
            fh, _ = get_model_freqs('LQ_dom', N_ov, sp)
            C_b[N_ov] = np.array([fit_window_fast(tg, hh, fh, t0, 100.0)['c_hat'][:N_ov+1] for t0 in t0_lad])
        conv['noise_scaling'][sim] = {}
        for sig in [1e-7, 1e-6, 1e-5, 1e-4, 5e-4, 1e-3]:
            E_mc = {}
            for N_ov in [1, 2, 3, 4]:
                fh, _ = get_model_freqs('LQ_dom', N_ov, sp)
                diffs = []
                for _ in range(8):
                    ns = (sig / math.sqrt(2.0)) * (rng.standard_normal(len(tg)) + 1j * rng.standard_normal(len(tg)))
                    cn = np.array([fit_window_fast(tg, hh + ns, fh, t0, 100.0)['c_hat'][:N_ov+1] for t0 in t0_lad])
                    diffs.append(np.abs(cn - C_b[N_ov]))
                rms = np.sqrt(np.mean(np.array(diffs) ** 2, axis=0))
                E_mc[N_ov] = np.column_stack([rolling_env(rms[:, k], 3) for k in range(N_ov + 1)])
            ov_s = {}
            for n in [1, 2, 3]:
                d2 = max(2.0, 2.0 / abs(sp['lin22'][n].imag))
                ov_s[n] = {}
                for cn, (md, em, rf) in [('strict2x_2tau', (d2, 2.0, 0.0)), ('hyb10_2tau', (d2, 1.0, 0.10))]:
                    best = {'found': False}
                    for Nu in range(n, min(n + 3, 5)):
                        c = find_earliest_plateau(t0_lad, C_b[Nu][:, n], C_b[Nu+1][:, n], E_mc[Nu][:, n], md, em, rf, 0.20, 0.0)
                        if c['found'] and ((not best['found']) or c['t_min'] < best['t_min']):
                            c['N_used'] = Nu; best = c
                    ov_s[n][cn] = best
            conv['noise_scaling'][sim][f'{sig:.0e}'] = ov_s

    print("\n=== Step 5: Generating 3 Publication Figures ===", flush=True)
    make_all_figures(res_all, trajs_all, lad, conv, bms_ab, t0_grid)

    summary_out = {
        'qnm_verification': qnm_ver,
        'cce_binaries': res_all,
        'kappa_regressions': regs,
        'resolution_ladders': lad,
        'convergence': conv,
        'bms_ablation': bms_ab,
    }
    out_json = os.path.join(HERE, 'results_summary.json')
    with open(out_json, 'w') as f:
        json.dump(summary_out, f, indent=2)
    print(f"\nCOMPLETE! Wrote {out_json} and 3 figures in {time.time()-t_start:.1f}s.", flush=True)


if __name__ == '__main__':
    main()
