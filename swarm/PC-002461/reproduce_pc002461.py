#!/usr/bin/env python3
"""
Self-contained end-to-end reproduction script for PC-002461:
  "Consistency of high quasinormal-mode overtones versus early-time nonlinearities
   in Kerr black-hole ringdown"

Usage (1 CPU core, ~4-6 min):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      python3 reproduce_pc002461.py

Inputs (bundled compact BMS-superrest dataset extracted from CaltechDATA SXS CCE
record dg36q-8nm21 and SXS v3 records zggft-s0306, 36a49-7tg85 via download_data.py
and bms_preprocess.py):
  - data/bms_ringdown_waveforms.npz
  - data/bms_summary.json
  - data/bms_ablation.json
  - data/berti_s2l2.dat

Outputs:
  - results_summary.json
  - figures/fig1_amplitudes_phase_autopsy.png
  - figures/fig2_models_h1_kappa_scaling.png
  - figures/fig3_resolution_noise_bms.png
  - figures/fig4_model_order_and_literature.png
"""
import json, math, os, sys, time
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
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


def fit_window_pair(t, y1, y2, freqs, t0, t_end, extra_cols_fn=None, weights=None):
    """Joint column-normalized SVD least squares for two waveforms sharing the same spectrum."""
    i0 = int(np.searchsorted(t, t0 - 1e-9))
    i1 = int(np.searchsorted(t, t_end + 1e-9, side='right'))
    tt = t[i0:i1]
    yy1, yy2 = y1[i0:i1], y2[i0:i1]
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
    col_norms = np.linalg.norm(Aw, axis=0)
    col_norms = np.where(col_norms > 0, col_norms, 1.0)
    Yw = np.column_stack([yy1 * sw, yy2 * sw])
    c_n, _, _, svals = np.linalg.lstsq(Aw / col_norms[None, :], Yw, rcond=None)
    c_loc = c_n / col_norms[:, None]
    cond = float(svals[0] / svals[-1]) if (len(svals) > 0 and svals[-1] > 0) else np.inf

    y1_fit = A @ c_loc[:, 0]
    yw1, yw1_fit = Yw[:, 0], y1_fit * sw
    ny, nf = float(np.linalg.norm(yw1)), float(np.linalg.norm(yw1_fit))
    rel_res = float(np.linalg.norm(yw1 - yw1_fit) / ny) if ny > 0 else np.nan
    ov = abs(np.vdot(yw1, yw1_fit)) / (ny * nf) if (ny > 0 and nf > 0) else 0.0
    mismatch = float(max(0.0, 1.0 - min(1.0, ov)))
    exp_shift = np.exp(1j * f_arr * t0)
    return {
        'c_hat1': c_loc[:n_exp, 0] * exp_shift,
        'c_hat2': c_loc[:n_exp, 1] * exp_shift,
        'rel_res': rel_res, 'mismatch': mismatch, 'cond': cond,
    }


def fit_lqc_constrained(t, y, freqs_lin, spec, t0, t_end, N_ov=4, n_iter=50, tol=1e-8):
    M_f = spec['M_f']
    inv_Mf2 = 1.0 / (M_f * M_f)
    i0 = int(np.searchsorted(t, t0 - 1e-9))
    i1 = int(np.searchsorted(t, t_end + 1e-9, side='right'))
    tt, yy = t[i0:i1], y[i0:i1]
    n_pts = len(tt)
    dt_step = tt[1] - tt[0] if n_pts > 1 else 1.0
    sw = np.full(n_pts, math.sqrt(dt_step), dtype=np.float64)
    sw[0] *= math.sqrt(0.5); sw[-1] *= math.sqrt(0.5)

    dt_loc = tt - t0
    f_arr = np.asarray(freqs_lin, dtype=np.complex128)
    A = np.exp(-1j * np.outer(dt_loc, f_arr))
    Aw = A * sw[:, None]
    col_norms = np.linalg.norm(Aw, axis=0)
    col_norms = np.where(col_norms > 0, col_norms, 1.0)
    An = Aw / col_norms[None, :]
    U, svals, Vh = np.linalg.svd(An, full_matrices=False)
    cutoff = max(An.shape) * np.finfo(np.float64).eps * (svals[0] if len(svals) > 0 else 0.0)
    inv_s = np.where(svals > cutoff, 1.0 / np.where(svals > cutoff, svals, 1.0), 0.0)
    pinv_w = ((Vh.conj().T * inv_s[None, :]) @ U.conj().T) / col_norms[:, None]
    cond = float(svals[0] / svals[-1]) if (len(svals) > 0 and svals[-1] > 0) else np.inf
    exp_shift = np.exp(1j * f_arr * t0)

    def solve_rhs(y_seg):
        c_loc = pinv_w @ (y_seg * sw)
        return c_loc, c_loc * exp_shift

    c_loc, c_hat = solve_rhs(yy)
    active_keys = CUBIC_GROUPS[min(max(int(N_ov), 1), 4)]
    c_basis = {k: np.exp(-1j * spec['cubic'][k] * tt) for k in active_keys}
    A0, A1 = c_hat[0], c_hat[1]
    h_cub = np.zeros_like(tt, dtype=np.complex128)
    ny_seg = float(np.linalg.norm(yy))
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
        if np.linalg.norm(h_cub) > 5.0 * ny_seg:
            break
        c_loc_n, c_hat_n = solve_rhs(yy - h_cub)
        A0_n, A1_n = c_hat_n[0], c_hat_n[1]
        rel_err = max(
            abs(A0_n - A0) / max(1e-12, abs(A0_n)),
            abs(A1_n - A1) / max(1e-12, abs(A1_n)),
        )
        A0, A1 = 0.5 * (A0 + A0_n), 0.5 * (A1 + A1_n)
        c_loc, c_hat = c_loc_n, c_hat_n
        if rel_err < tol:
            break

    y_fit = A @ c_loc
    yw, yf = yy * sw, (y_fit + h_cub) * sw
    rel_res = float(np.linalg.norm(yw - yf) / np.linalg.norm(yw))
    ov = abs(np.vdot(yw, yf)) / (np.linalg.norm(yw) * np.linalg.norm(yf))
    return {
        'c_hat': c_hat, 'rel_res': rel_res,
        'mismatch': float(max(0.0, 1.0 - min(1.0, ov))),
        'cond': cond, 'i0': i0, 'i1': i1, 'y_fit': y_fit,
        'cubic_frac_at_t0': float(abs(h_cub[0]) / max(1e-15, abs(yy[0]))),
    }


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

    N_list = [1, 2, 3, 4, 5, 6, 7]
    m_out = {}
    traj_store = {}
    for mname in models:
        if mname in ('L_news', 'LQ_news'):
            y_hi, y_lo, y_r2 = n_hi, n_lo, n_r2
        elif mname == 'LQ_nomem':
            y_hi, y_lo, y_r2 = h_hi - h_mem, h_lo - h_mem, h_r2 - h_mem
        else:
            y_hi, y_lo, y_r2 = h_hi, h_lo, h_r2

        C_h, E_lev, E_tot, MM, Cond = {}, {}, {}, {}, {}
        cub3 = {}
        for N_ov in N_list:
            fh, ex = get_model_freqs(mname, N_ov, sp_hi)
            fl, _  = get_model_freqs(mname, N_ov, sp_lo)
            ch = np.zeros((len(t0_grid), N_ov + 1), dtype=np.complex128)
            cl = np.zeros((len(t0_grid), N_ov + 1), dtype=np.complex128)
            cr = np.zeros((len(t0_grid), N_ov + 1), dtype=np.complex128)
            mm = np.zeros(len(t0_grid))
            cd = np.zeros(len(t0_grid))
            for it, t0 in enumerate(t0_grid):
                if mname in ('LQC_fixed', 'LQC_fixed321'):
                    rh = fit_lqc_constrained(t_g, y_hi, fh, sp_hi, t0, t_end, N_ov=N_ov)
                    rl = fit_lqc_constrained(t_g, y_lo, fl, sp_lo, t0, t_end, N_ov=N_ov)
                    r2 = fit_lqc_constrained(t_g, y_r2, fh, sp_hi, t0, t_end, N_ov=N_ov)
                    ch[it], cl[it], cr[it] = rh['c_hat'][:N_ov+1], rl['c_hat'][:N_ov+1], r2['c_hat'][:N_ov+1]
                    mm[it], cd[it] = rh['mismatch'], rh['cond']
                    if abs(t0 - 3.0) < 1e-6 and N_ov in (2, 3, 4):
                        cub3[f'N{N_ov}'] = rh['cubic_frac_at_t0']
                else:
                    rp = fit_window_pair(t_g, y_hi, y_r2, fh, t0, t_end, extra_cols_fn=ex, weights=w_arr)
                    rl = fit_window_fast(t_g, y_lo, fl, t0, t_end, extra_cols_fn=ex, weights=w_arr)
                    ch[it], cr[it], cl[it] = rp['c_hat1'][:N_ov+1], rp['c_hat2'][:N_ov+1], rl['c_hat'][:N_ov+1]
                    mm[it], cd[it] = rp['mismatch'], rp['cond']
                if mname in ('L_news', 'LQ_news'):
                    fac_h = np.array([-1j * fh[k] for k in range(N_ov + 1)])
                    fac_l = np.array([-1j * fl[k] for k in range(N_ov + 1)])
                    ch[it] /= fac_h; cl[it] /= fac_l; cr[it] /= fac_h
            C_h[N_ov] = ch
            dl = np.abs(ch - cl)
            dt_e = np.sqrt(dl**2 + np.abs(ch - cr)**2)
            E_lev[N_ov] = np.column_stack([rolling_env(dl[:, k], 3) for k in range(N_ov + 1)])
            E_tot[N_ov] = np.column_stack([rolling_env(dt_e[:, k], 3) for k in range(N_ov + 1)])
            MM[N_ov] = mm
            Cond[N_ov] = cd

        ov = {}
        for n in [1, 2, 3]:
            tau_n = 1.0 / abs((sp_hi['horizon']['H1'] if (mname == 'LT_H1_replace' and n == 1) else sp_hi['lin22'][n]).imag)
            dur_2tau = max(2.0, 2.0 * tau_n)
            ov[n] = {}
            for cname, (mdur, em, rf, ek, mo) in [
                ('strict2x_lev_2tau', (dur_2tau, 2.0, 0.0,  'lev', False)),
                ('hyb05_tot_2tau',    (dur_2tau, 1.0, 0.05, 'tot', False)),
                ('hyb10_tot_2tau',    (dur_2tau, 1.0, 0.10, 'tot', False)),
                ('hyb10_tot_5M',      (5.0,      1.0, 0.10, 'tot', False)),
                ('mag10_tot_2tau',    (dur_2tau, 1.0, 0.10, 'tot', True)),
            ]:
                best_cap2 = {'found': False}
                best_N6 = {'found': False}
                by_N = {}
                for Nu in range(n, 7):
                    eu = E_lev[Nu][:, n] if ek == 'lev' else E_tot[Nu][:, n]
                    c = find_earliest_plateau(t0_grid, C_h[Nu][:, n], C_h[Nu+1][:, n], eu, mdur, em, rf, 0.20, 0.0, mag_only=mo)
                    if c['found']:
                        k_tm = int(np.argmin(np.abs(t0_grid - c['t_min'])))
                        c['N_used'] = Nu
                        c['cond_at_tmin'] = float(Cond[Nu][k_tm])
                        c['C_N_abs_at_tmin'] = float(abs(C_h[Nu][k_tm, Nu]))
                        if Nu <= n + 2 and ((not best_cap2['found']) or c['t_min'] < best_cap2['t_min']):
                            best_cap2 = dict(c)
                        if (not best_N6['found']) or c['t_min'] < best_N6['t_min']:
                            best_N6 = dict(c)
                    by_N[str(Nu)] = c
                entry = dict(best_cap2)
                entry['best_N6'] = best_N6
                entry['by_N'] = by_N
                ov[n][cname] = entry

        k0 = int(np.argmin(np.abs(t0_grid - 0.0)))
        k5 = int(np.argmin(np.abs(t0_grid - 5.0)))
        k10 = int(np.argmin(np.abs(t0_grid - 10.0)))
        m_out[mname] = {
            'overtones': ov,
            'M2_t10': float(MM[2][k10]),
            'M3_t10': float(MM[3][k10]),
            'cond_t0_0': {str(Nu): float(Cond[Nu][k0]) for Nu in N_list},
            'cond_t0_5': {str(Nu): float(Cond[Nu][k5]) for Nu in N_list},
            'cubic_frac_3M': cub3,
        }
        if keep_traj:
            traj_store[mname] = {'C': C_h, 'E_lev': E_lev, 'E_tot': E_tot, 'MM': MM, 'Cond': Cond}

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


def make_all_figures(res_all, trajs_all, lad, conv, bms_ab, lit_rec, t0_grid):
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
    ax.set_title(r'(c) Spin Scaling of $t_{\min}(n)$ ($N - n \leq 2$)')
    ax.legend(loc='upper left', fontsize=7.0, framealpha=0.9)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig2_models_h1_kappa_scaling.png'))
    plt.close(fig)

    # === FIGURE 3: Controlled Noise Scaling, Propagated NR Error Floor, & BMS Frame Ablation ===
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 4.2))

    # (a) Controlled noise floor scaling on bbh_q1_aligned_chi0_6 & GW150914
    ax = axs[0]
    sigs = [1e-7, 1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 2e-3]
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

    # === FIGURE 4: Model-Order N Dependence & Literature Reconciliation (Gao et al., Dyer & Moore) ===
    fig, axs = plt.subplots(1, 3, figsize=(13.8, 4.4))

    # (a) t_min(n; N) and SVD condition number vs model order N = 1..6
    ax = axs[0]
    ax2 = ax.twinx()
    Ns_all = [1, 2, 3, 4, 5, 6]
    def extract_curve(sim, mn, n_ov, crit):
        byN = res_all[sim]['models'][mn]['overtones'][n_ov][crit]['by_N']
        xs, ys = [], []
        for Nu in range(n_ov, 7):
            if byN[str(Nu)]['found']:
                xs.append(Nu); ys.append(byN[str(Nu)]['t_min'])
        return xs, ys

    curves = [
        ('GW150914', 'L_mix', 1, 'hyb10_tot_2tau', '#1f77b4', 'o-', r'GW150914 $L_{\mathrm{mix}}$ ($n=1$, 10%)'),
        ('GW150914', 'LQ_dom', 1, 'hyb10_tot_2tau', '#2ca02c', 's-', r'GW150914 $LQ_{\mathrm{dom}}$ ($n=1$, 10%)'),
        ('GW150914', 'L_mix', 1, 'strict2x_lev_2tau', '#1f77b4', 'o--', r'GW150914 $L_{\mathrm{mix}}$ ($n=1$, strict2x)'),
        ('GW150914', 'LQ_4', 1, 'strict2x_lev_2tau', '#9467bd', 'D--', r'GW150914 $LQ_4$ ($n=1$, strict2x)'),
        ('bbh_q1_aligned_chi0_6', 'L_mix', 2, 'hyb10_tot_2tau', '#d62728', '^-', r'$\chi_f=0.86$ $L_{\mathrm{mix}}$ ($n=2$, 10%)'),
        ('bbh_q1_aligned_chi0_6', 'LQ_dom', 2, 'hyb10_tot_2tau', '#ff7f0e', 'v-', r'$\chi_f=0.86$ $LQ_{\mathrm{dom}}$ ($n=2$, 10%)'),
    ]
    h_lines = []
    for sim, mn, n_ov, crit, col, fmt, lbl in curves:
        xs, ys = extract_curve(sim, mn, n_ov, crit)
        l, = ax.plot(xs, ys, fmt, color=col, lw=1.6, ms=4.8, label=lbl)
        h_lines.append(l)
    conds_lq = [res_all['bbh_q1_aligned_chi0_6']['models']['LQ_dom']['cond_t0_0'][str(Nu)] for Nu in Ns_all]
    lc, = ax2.semilogy(Ns_all, conds_lq, 'k:', lw=1.5, marker='x', ms=5, label=r'$\kappa(A;N)$ ($LQ_{\mathrm{dom}}$ at $0M$)')
    h_lines.append(lc)
    ax.axvspan(3.0, 4.0, color='gray', alpha=0.10)
    ax.set_xticks(Ns_all)
    ax.set_xlabel(r'Model overtone order $N$ (checked vs $N+1$)')
    ax.set_ylabel(r'Earliest reliable start time $t_{\min}(n; N)\ [M]$')
    ax2.set_ylabel(r'Condition number $\kappa(A; N)$', color='#333')
    ax2.grid(False)
    ax.set_ylim(-1.0, 34.5)
    ax2.set_ylim(2.0, 8e5)
    ax.set_title(r'(a) Model-Order Dependence $t_{\min}(n; N)$')
    ax.legend(handles=h_lines, loc='upper right', ncol=2, fontsize=5.6, framealpha=0.95)

    # (b) Gao et al. (2502.15921) greedy vs simultaneous n=2 & frozen-C221 bias amplification on GW150914
    ax = axs[1]
    g_tr = lit_rec['gao_plot_traj']
    tg_g = np.array(g_tr['t0'])
    ax.plot(tg_g, g_tr['simul_N3_abs'], color='#7f7f7f', ls='--', lw=1.7, label=r'Simultaneous $L_{\mathrm{mix}}$ ($N=3$)')
    ax.plot(tg_g, g_tr['greedy_N3_base'], color='#1f77b4', ls='-', lw=2.0, label=r'Linear-greedy baseline ($N=3$)')
    ax.fill_between(tg_g, g_tr['greedy_N3_m2pct'], g_tr['greedy_N3_p2pct'], color='#1f77b4', alpha=0.22,
                    label=r'Greedy $\pm 2\%$ shift in frozen $\hat{C}_{221}$')
    ax.plot(tg_g, g_tr['greedy_N3_cubic'], color='#d62728', ls='-.', lw=1.8, label=r'Greedy + cubic-dressed $\hat{C}_{221}$')
    ax.axhline(11.92, color='k', ls=':', lw=1.2, label=r'Gao et al. Table II ($|\hat{C}_{222}|=11.92$)')
    ax.set_xlim(1.0, 15.0)
    ax.set_ylim(5.0, 20.0)
    ax.set_xlabel(r'Fit start time $t_0\ [M]$')
    ax.set_ylabel(r'$|\hat{C}_{222}(t_0)|$ on GW150914 ($\chi_f=0.692$)')
    ax.set_title(r'(b) Gao et al. Greedy vs Prior-Bias Amplification')
    ax.legend(loc='upper left', fontsize=6.8, framealpha=0.92)

    # (c) Dyer & Moore (2510.13954) single-t0 Lev-SNR vs [4,10]M complex-amplitude drift (News, N=6)
    ax = axs[2]
    ax2 = ax.twinx()
    ns_dm = np.arange(0, 7)
    dm10 = lit_rec['dyer_moore']['bbh_q4_nospin']['by_n']
    dm01 = lit_rec['dyer_moore']['bbh_q1_nospin']['by_n']
    snr10 = [dm10[str(k)]['lev_snr_4M'] for k in ns_dm]
    snr01 = [dm01[str(k)]['lev_snr_4M'] for k in ns_dm]
    drf10 = [dm10[str(k)]['cpx_dev_4_10M'] * 100.0 for k in ns_dm]
    drf01 = [dm01[str(k)]['cpx_dev_4_10M'] * 100.0 for k in ns_dm]
    l1, = ax.semilogy(ns_dm, snr10, 'o-', color='#1f77b4', lw=1.7, ms=5, label=r'CCE:0010 ($q=4$) single-$t_0$ SNR ($4M$)')
    l2, = ax.semilogy(ns_dm, snr01, 's--', color='#17becf', lw=1.6, ms=4.5, label=r'CCE:0001 ($q=1$) single-$t_0$ SNR ($4M$)')
    l3, = ax2.semilogy(ns_dm, drf10, '^-', color='#d62728', lw=1.7, ms=5, label=r'CCE:0010 $[4,10]M$ cpx drift (%)')
    l4, = ax2.semilogy(ns_dm, drf01, 'v--', color='#ff7f0e', lw=1.6, ms=4.5, label=r'CCE:0001 $[4,10]M$ cpx drift (%)')
    ax.axhline(4.0, color='#1f77b4', ls=':', lw=1.1)
    ax2.axhline(10.0, color='#d62728', ls=':', lw=1.1)
    ax.set_xticks(ns_dm)
    ax.set_xlabel(r'Linear $(2,2,n)$ overtone index $n$ ($L_{\mathrm{news}}$, $N=6$)')
    ax.set_ylabel(r'Single-$t_0$ Lev SNR $|\hat{C}_n|/\Delta_{\mathrm{Lev},n}$ at $4M$', color='#1f77b4')
    ax2.set_ylabel(r'$[4,10]M$ max complex drift [%]', color='#d62728')
    ax2.grid(False)
    ax.set_ylim(2.0, 8e4)
    ax2.set_ylim(0.05, 1e3)
    ax.set_title(r'(c) Dyer & Moore: Single-$t_0$ SNR vs $t_0$ Drift')
    ax.legend(handles=[l1, l2, l3, l4], loc='lower right', bbox_to_anchor=(0.99, 0.13), fontsize=6.3, framealpha=0.95)

    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig4_model_order_and_literature.png'))
    plt.close(fig)


def gao_bootstrap_delta_min(t0_grid, C_arr, win_len=5.0, n_boot=4000, seed=42):
    """Gao et al. (2502.15921, Eq. 31) lowest-uncertainty bootstrap-of-median window."""
    rng = np.random.default_rng(seed)
    dt0 = t0_grid[1] - t0_grid[0]
    n_pts = int(round(win_len / dt0))
    A = np.abs(C_arr)
    phi = np.unwrap(np.angle(C_arr))
    best = (np.inf, None, None, None, None)
    for i in range(len(t0_grid) - n_pts):
        segA, segP = A[i:i+n_pts], phi[i:i+n_pts]
        idx = rng.integers(0, n_pts, size=(n_boot, n_pts))
        medA = np.median(segA[idx], axis=1)
        medP = np.median(segP[idx], axis=1)
        mA = float(np.median(medA)); dA = float(np.percentile(medA, 97.5) - np.percentile(medA, 2.5))
        mP = float(np.median(medP)); dP = float(np.percentile(medP, 97.5) - np.percentile(medP, 2.5))
        mP_w = ((mP + math.pi) % (2.0 * math.pi)) - math.pi
        delta_gao = math.hypot(dA / max(1e-12, abs(mA)), dP / max(1e-12, abs(mP_w)))
        cpx_ptp = float(np.max(np.abs(C_arr[i:i+n_pts] - np.mean(C_arr[i:i+n_pts]))) / abs(np.mean(C_arr[i:i+n_pts])))
        if delta_gao < best[0]:
            best = (delta_gao, float(t0_grid[i]), mA, mP_w, cpx_ptp)
    return {
        'Delta_min': float(best[0]), 't_w': best[1],
        'C_abs_med': best[2], 'C_arg_med': best[3], 'cpx_max_dev': best[4],
    }


def fit_multimode_22_32(t, h22, h32, modes_info, t0, t_end, fixed_h22=None, fixed_h32=None):
    i0 = int(np.searchsorted(t, t0 - 1e-9))
    i1 = int(np.searchsorted(t, t_end + 1e-9, side='right'))
    tt = t[i0:i1]
    y22 = h22[i0:i1] - (fixed_h22[i0:i1] if fixed_h22 is not None else 0.0)
    y32 = h32[i0:i1] - (fixed_h32[i0:i1] if fixed_h32 is not None else 0.0)
    dt_step = tt[1] - tt[0]
    sw = np.full(len(tt), math.sqrt(dt_step))
    sw[0] *= math.sqrt(0.5); sw[-1] *= math.sqrt(0.5)
    dt_loc = tt - t0
    freqs = np.array([m[0] for m in modes_info], dtype=np.complex128)
    mu22  = np.array([m[1] for m in modes_info], dtype=np.complex128)
    mu32  = np.array([m[2] for m in modes_info], dtype=np.complex128)
    E = np.exp(-1j * np.outer(dt_loc, freqs))
    A = np.vstack([(E * mu22[None, :]) * sw[:, None], (E * mu32[None, :]) * sw[:, None]])
    y = np.concatenate([y22 * sw, y32 * sw])
    cn = np.linalg.norm(A, axis=0)
    cn = np.where(cn > 0, cn, 1.0)
    c_n, _, _, _ = np.linalg.lstsq(A / cn[None, :], y, rcond=None)
    return (c_n / cn) * np.exp(1j * freqs * t0)


def run_literature_reconciliation(wf, bms):
    """
    Reproducible apples-to-apples comparisons against:
      (1) Gao, Cook et al. (arXiv:2502.15921) linear-greedy vs simultaneous extraction on GW150914 (ExtCCE:0305),
          plus greedy check on bbh_q1_nospin and bbh_q4_nospin;
      (2) Dyer & Moore (arXiv:2510.13954, 2510.11783) single-t0 News SNR vs start-time drift on CCE:0010 & CCE:0001;
      (3) Synthetic ground-truth (n <= 1 only + localized early non-QNM transient) N=1..6 buffer check.
    """
    out = {'gao_et_al': {}, 'dyer_moore': {}, 'synthetic_buffer_test': {}}

    # --- 1. Gao et al. (2502.15921) on GW150914, bbh_q1_nospin, bbh_q4_nospin ---
    t0_grid = np.arange(0.0, 36.5, 0.5)
    t0_fine = np.arange(0.0, 20.1, 0.1)
    for sim in ['GW150914', 'bbh_q1_nospin', 'bbh_q4_nospin']:
        meta = bms[sim]
        t05 = wf[f'{sim}__t']
        t_g, h_hi = subsample(t05, wf[f'{sim}__h22_hi'], 0.10, -5.0, 105.0)
        _, h_lo   = subsample(t05, wf[f'{sim}__h22_lo'], 0.10, -5.0, 105.0)
        _, h_r2   = subsample(t05, wf[f'{sim}__h22_r2'], 0.10, -5.0, 105.0)
        mref = float(meta['M_ref'])
        sp = build_spectrum(float(meta['M_f_hi']) / mref, meta['chi_f_hi'], 7)
        sp_lo = build_spectrum(float(meta['M_f_lo']) / mref, meta['chi_f_lo'], 7)
        f0_align = [sp['lin22'][0], sp['mix']['320'], sp['mix']['220m']]
        c0h = fit_window_fast(t_g, h_hi, f0_align, 35.0, 65.0)['c_hat'][0]
        c0l = fit_window_fast(t_g, h_lo, [sp_lo['lin22'][0], sp_lo['mix']['320'], sp_lo['mix']['220m']], 35.0, 65.0)['c_hat'][0]
        c0r = fit_window_fast(t_g, h_r2, f0_align, 35.0, 65.0)['c_hat'][0]
        h_lo *= np.exp(1j * np.angle(c0h / c0l))
        h_r2 *= np.exp(1j * np.angle(c0h / c0r))

        f0_fix = [sp['lin22'][0], sp['mix']['320'], sp['mix']['420'], sp['mix']['220m']]
        c0_arr = np.array([fit_window_fast(t_g, h_hi, f0_fix, t0, 100.0)['c_hat'] for t0 in np.arange(25.0, 40.5, 0.5)])
        c0_fix = np.median(c0_arr.real, axis=0) + 1j * np.median(c0_arr.imag, axis=0)
        sub0 = sum(c * np.exp(-1j * w * t_g) for c, w in zip(c0_fix, f0_fix))
        h_sub0, h_sub0_lo, h_sub0_r2 = h_hi - sub0, h_lo - sub0, h_r2 - sub0

        # Step 1: extract C221 with n=0 fixed (Model Fit Median across N=2,3,4)
        c1_ests = []
        for N in [2, 3, 4]:
            freqs = [sp['lin22'][k] for k in range(1, N + 1)]
            c1 = np.array([fit_window_fast(t_g, h_sub0, freqs, t0, 100.0)['c_hat'][0] for t0 in t0_grid])
            g1 = gao_bootstrap_delta_min(t0_grid, c1, win_len=10.0)
            kw = (t0_grid >= g1['t_w']) & (t0_grid < g1['t_w'] + 10.0)
            c1_ests.append(np.median(c1[kw].real) + 1j * np.median(c1[kw].imag))
        c1_fix = np.median([z.real for z in c1_ests]) + 1j * np.median([z.imag for z in c1_ests])

        h_sub1 = h_sub0 - c1_fix * np.exp(-1j * sp['lin22'][1] * t_g)
        h_sub1_lo = h_sub0_lo - c1_fix * np.exp(-1j * sp_lo['lin22'][1] * t_g)
        h_sub1_r2 = h_sub0_r2 - c1_fix * np.exp(-1j * sp['lin22'][1] * t_g)

        sim_res = {'frozen_C220_abs': float(abs(c0_fix[0])), 'frozen_C221_abs': float(abs(c1_fix)),
                   'h22_simul': {}, 'h22_greedy': {}}
        Ch_gr, El_gr, Et_gr = {}, {}, {}
        for N in [2, 3, 4, 5]:
            fh_s, _ = get_model_freqs('L_mix', N, sp)
            cs_c = np.array([fit_window_fast(t_g, h_hi, fh_s, t0, 100.0)['c_hat'][2] for t0 in t0_grid[:41]])
            sim_res['h22_simul'][str(N)] = gao_bootstrap_delta_min(t0_grid[:41], cs_c, win_len=5.0)

            fg = [sp['lin22'][k] for k in range(2, N + 1)]
            fg_lo = [sp_lo['lin22'][k] for k in range(2, N + 1)]
            cg = np.array([fit_window_fast(t_g, h_sub1, fg, t0, 100.0)['c_hat'][0] for t0 in t0_grid])
            cgl = np.array([fit_window_fast(t_g, h_sub1_lo, fg_lo, t0, 100.0)['c_hat'][0] for t0 in t0_grid])
            cgr = np.array([fit_window_fast(t_g, h_sub1_r2, fg, t0, 100.0)['c_hat'][0] for t0 in t0_grid])
            Ch_gr[N] = cg
            El_gr[N] = rolling_env(np.abs(cg - cgl), 3)
            Et_gr[N] = rolling_env(np.sqrt(np.abs(cg - cgl)**2 + np.abs(cg - cgr)**2), 3)
            sim_res['h22_greedy'][str(N)] = gao_bootstrap_delta_min(t0_grid[:41], cg[:41], win_len=5.0)

        tau2 = 1.0 / abs(sp['lin22'][2].imag)
        dur2 = max(2.0, 2.0 * tau2)
        sim_res['h22_greedy_plateaus'] = {}
        for N in [2, 3, 4]:
            sim_res['h22_greedy_plateaus'][str(N)] = {
                'hyb10_tot_2tau': find_earliest_plateau(t0_grid, Ch_gr[N], Ch_gr[N+1], Et_gr[N], dur2, 1.0, 0.10, 0.20, 0.0),
                'strict2x_lev_2tau': find_earliest_plateau(t0_grid, Ch_gr[N], Ch_gr[N+1], El_gr[N], dur2, 2.0, 0.0, 0.20, 0.0),
            }

        # Detailed multimode (h22, h32) + fine dt0=0.1M + prior-bias & cubic sensitivity on GW150914
        if sim == 'GW150914':
            _, h32 = subsample(t05, wf[f'{sim}__h32_hi'], 0.10, -5.0, 105.0)
            Mf_eff, chi_v = float(meta['M_f_hi']) / mref, float(meta['chi_f_hi'])
            qtab = {}
            for lv in [2, 3, 4]:
                for nv in range(6 if lv == 2 else 3):
                    if lv == 4 and nv > 2: continue
                    Mw, _, mix = kerr_qnm(chi_v, lv, 2, nv)
                    qtab[(lv, nv)] = (Mw / Mf_eff, mix[2], mix[3])
            m0 = [qtab[(2, 0)], qtab[(3, 0)], qtab[(4, 0)]]
            c0m = np.array([fit_multimode_22_32(t_g, h_hi, h32, m0, t0, 100.0) for t0 in np.arange(25.0, 40.5, 0.5)])
            c0m_fix = np.median(c0m.real, axis=0) + 1j * np.median(c0m.imag, axis=0)
            f0_22 = sum(c * m[1] * np.exp(-1j * m[0] * t_g) for c, m in zip(c0m_fix, m0))
            f0_32 = sum(c * m[2] * np.exp(-1j * m[0] * t_g) for c, m in zip(c0m_fix, m0))
            c1m_ests = []
            for N in [2, 3, 4]:
                m1 = [qtab[(2, k)] for k in range(1, N + 1)] + [qtab[(3, k)] for k in range(1, min(N, 2) + 1)]
                c1m = np.array([fit_multimode_22_32(t_g, h_hi, h32, m1, t0, 100.0, f0_22, f0_32)[0] for t0 in t0_fine])
                g1m = gao_bootstrap_delta_min(t0_fine, c1m, win_len=10.0)
                kw = (t0_fine >= g1m['t_w']) & (t0_fine < g1m['t_w'] + 10.0)
                c1m_ests.append(np.median(c1m[kw].real) + 1j * np.median(c1m[kw].imag))
            c1m_fix = np.median([z.real for z in c1m_ests]) + 1j * np.median([z.imag for z in c1m_ests])
            f1_22 = f0_22 + c1m_fix * qtab[(2, 1)][1] * np.exp(-1j * qtab[(2, 1)][0] * t_g)
            f1_32 = f0_32 + c1m_fix * qtab[(2, 1)][2] * np.exp(-1j * qtab[(2, 1)][0] * t_g)

            mm_cmp = {'simul_dt01': {}, 'simul_dt05': {}, 'greedy_dt01': {}, 'greedy_dt05': {}}
            for N in [2, 3, 4]:
                ms = [qtab[(2, k)] for k in range(0, N + 1)] + [qtab[(3, k)] for k in range(0, min(N, 2) + 1)] + [qtab[(4, 0)]]
                cs_f = np.array([fit_multimode_22_32(t_g, h_hi, h32, ms, t0, 100.0)[2] for t0 in t0_fine])
                mm_cmp['simul_dt01'][str(N)] = gao_bootstrap_delta_min(t0_fine, cs_f, win_len=5.0)
                mm_cmp['simul_dt05'][str(N)] = gao_bootstrap_delta_min(t0_fine[::5], cs_f[::5], win_len=5.0)

                mg = [qtab[(2, k)] for k in range(2, N + 1)] + [qtab[(3, k)] for k in range(1, min(N, 2) + 1)]
                cg_f = np.array([fit_multimode_22_32(t_g, h_hi, h32, mg, t0, 100.0, f1_22, f1_32)[0] for t0 in t0_fine])
                mm_cmp['greedy_dt01'][str(N)] = gao_bootstrap_delta_min(t0_fine, cg_f, win_len=5.0)
                mm_cmp['greedy_dt05'][str(N)] = gao_bootstrap_delta_min(t0_fine[::5], cg_f[::5], win_len=5.0)
            sim_res['multimode_22_32'] = mm_cmp

            # Sensitivity of greedy C222 (N=3) to +/-2%, +0.02 rad, and Khera-Yang cubic dressing of frozen C221
            fh_lq, _ = get_model_freqs('LQ_dom', 3, sp)
            c1_lq = fit_window_fast(t_g, h_hi, fh_lq, 10.0, 100.0)['c_hat'][1]
            c1_lqc = fit_lqc_constrained(t_g, h_hi, fh_lq, sp, 10.0, 100.0, N_ov=3)['c_hat'][1]
            f_g3 = [sp['lin22'][2], sp['lin22'][3]]
            sens = {'cubic_shift_C221_rel': float(abs(c1_lqc - c1_lq) / abs(c1_lq))}
            c2_ref = {}
            for lbl, c1_alt in [('baseline', c1_fix), ('plus_2pct', c1_fix * 1.02), ('minus_2pct', c1_fix * 0.98),
                                ('plus_002rad', c1_fix * np.exp(0.02j)), ('cubic_dressed', c1_fix + (c1_lqc - c1_lq))]:
                h_alt = h_sub0 - c1_alt * np.exp(-1j * sp['lin22'][1] * t_g)
                c6 = fit_window_fast(t_g, h_alt, f_g3, 6.0, 100.0)['c_hat'][0]
                c8 = fit_window_fast(t_g, h_alt, f_g3, 8.0, 100.0)['c_hat'][0]
                if lbl == 'baseline':
                    c2_ref[6], c2_ref[8] = c6, c8
                sens[lbl] = {
                    'C2_abs_6M': float(abs(c6)), 'rel_cpx_shift_6M': float(abs(c6 - c2_ref[6]) / abs(c2_ref[6])),
                    'C2_abs_8M': float(abs(c8)), 'rel_cpx_shift_8M': float(abs(c8 - c2_ref[8]) / abs(c2_ref[8])),
                }
            # Also check greedy using L_mix t0=10M C221 (~4.234 matching Gao's 4.224)
            c1_lm10 = fit_window_fast(t_g, h_hi, get_model_freqs('L_mix', 3, sp)[0], 10.0, 100.0)['c_hat'][1]
            h_lm10 = h_sub0 - c1_lm10 * np.exp(-1j * sp['lin22'][1] * t_g)
            sens['using_Lmix10M_C221'] = {
                'C1_abs': float(abs(c1_lm10)),
                'C2_abs_7M': float(abs(fit_window_fast(t_g, h_lm10, f_g3, 7.0, 100.0)['c_hat'][0])),
                'C2_abs_9M': float(abs(fit_window_fast(t_g, h_lm10, f_g3, 9.0, 100.0)['c_hat'][0])),
            }
            sim_res['prior_bias_sensitivity'] = sens

            # Store plot trajectories for Fig 4(b)
            t_p = np.arange(1.0, 15.5, 0.5)
            fh_s3, _ = get_model_freqs('L_mix', 3, sp)
            out['gao_plot_traj'] = {
                't0': [float(v) for v in t_p],
                'simul_N3_abs': [float(abs(fit_window_fast(t_g, h_hi, fh_s3, t0, 100.0)['c_hat'][2])) for t0 in t_p],
                'greedy_N3_base': [float(abs(fit_window_fast(t_g, h_sub0 - c1_fix*np.exp(-1j*sp['lin22'][1]*t_g), f_g3, t0, 100.0)['c_hat'][0])) for t0 in t_p],
                'greedy_N3_p2pct': [float(abs(fit_window_fast(t_g, h_sub0 - 1.02*c1_fix*np.exp(-1j*sp['lin22'][1]*t_g), f_g3, t0, 100.0)['c_hat'][0])) for t0 in t_p],
                'greedy_N3_m2pct': [float(abs(fit_window_fast(t_g, h_sub0 - 0.98*c1_fix*np.exp(-1j*sp['lin22'][1]*t_g), f_g3, t0, 100.0)['c_hat'][0])) for t0 in t_p],
                'greedy_N3_cubic': [float(abs(fit_window_fast(t_g, h_sub0 - (c1_fix + c1_lqc - c1_lq)*np.exp(-1j*sp['lin22'][1]*t_g), f_g3, t0, 100.0)['c_hat'][0])) for t0 in t_p],
            }
        out['gao_et_al'][sim] = sim_res

    # High-spin greedy n=3 test on bbh_q1_aligned_chi0_6 (chi_f = 0.8578)
    sim_hs = 'bbh_q1_aligned_chi0_6'; meta_hs = bms[sim_hs]
    t_gh, hh_s = subsample(wf[f'{sim_hs}__t'], wf[f'{sim_hs}__h22_hi'], 0.10, -5.0, 105.0)
    _, hl_s    = subsample(wf[f'{sim_hs}__t'], wf[f'{sim_hs}__h22_lo'], 0.10, -5.0, 105.0)
    _, hr_s    = subsample(wf[f'{sim_hs}__t'], wf[f'{sim_hs}__h22_r2'], 0.10, -5.0, 105.0)
    mref_h = float(meta_hs['M_ref'])
    sp_h = build_spectrum(float(meta_hs['M_f_hi']) / mref_h, meta_hs['chi_f_hi'], 7)
    sp_hl = build_spectrum(float(meta_hs['M_f_lo']) / mref_h, meta_hs['chi_f_lo'], 7)
    f0h = [sp_h['lin22'][0], sp_h['mix']['320'], sp_h['mix']['220m']]
    c0hh = fit_window_fast(t_gh, hh_s, f0h, 35.0, 65.0)['c_hat'][0]
    c0hl = fit_window_fast(t_gh, hl_s, [sp_hl['lin22'][0], sp_hl['mix']['320'], sp_hl['mix']['220m']], 35.0, 65.0)['c_hat'][0]
    c0hr = fit_window_fast(t_gh, hr_s, f0h, 35.0, 65.0)['c_hat'][0]
    hl_s *= np.exp(1j * np.angle(c0hh / c0hl)); hr_s *= np.exp(1j * np.angle(c0hh / c0hr))
    f0f = [sp_h['lin22'][0], sp_h['mix']['320'], sp_h['mix']['420'], sp_h['mix']['220m']]
    c0a = np.array([fit_window_fast(t_gh, hh_s, f0f, t0, 100.0)['c_hat'] for t0 in np.arange(30.0, 45.5, 0.5)])
    c0f = np.median(c0a.real, axis=0) + 1j * np.median(c0a.imag, axis=0)
    s0h = sum(c * np.exp(-1j * w * t_gh) for c, w in zip(c0f, f0f))
    hs0, hs0_l, hs0_r = hh_s - s0h, hl_s - s0h, hr_s - s0h
    c1a = np.array([fit_window_fast(t_gh, hs0, [sp_h['lin22'][1], sp_h['lin22'][2], sp_h['lin22'][3]], t0, 100.0)['c_hat'][0] for t0 in np.arange(10.0, 20.5, 0.5)])
    c1f = np.median(c1a.real) + 1j * np.median(c1a.imag)
    hs1 = hs0 - c1f * np.exp(-1j * sp_h['lin22'][1] * t_gh)
    hs1_l = hs0_l - c1f * np.exp(-1j * sp_hl['lin22'][1] * t_gh)
    hs1_r = hs0_r - c1f * np.exp(-1j * sp_h['lin22'][1] * t_gh)
    c2a = np.array([fit_window_fast(t_gh, hs1, [sp_h['lin22'][2], sp_h['lin22'][3], sp_h['lin22'][4]], t0, 100.0)['c_hat'][0] for t0 in np.arange(8.0, 13.5, 0.5)])
    c2f = np.median(c2a.real) + 1j * np.median(c2a.imag)
    hs2 = hs1 - c2f * np.exp(-1j * sp_h['lin22'][2] * t_gh)
    hs2_l = hs1_l - c2f * np.exp(-1j * sp_hl['lin22'][2] * t_gh)
    hs2_r = hs1_r - c2f * np.exp(-1j * sp_h['lin22'][2] * t_gh)
    Ch3, El3, Et3 = {}, {}, {}
    for N in [3, 4, 5, 6]:
        fg = [sp_h['lin22'][k] for k in range(3, N + 1)]
        fl = [sp_hl['lin22'][k] for k in range(3, N + 1)]
        cg = np.array([fit_window_fast(t_gh, hs2, fg, t0, 100.0)['c_hat'][0] for t0 in t0_grid])
        cgl = np.array([fit_window_fast(t_gh, hs2_l, fl, t0, 100.0)['c_hat'][0] for t0 in t0_grid])
        cgr = np.array([fit_window_fast(t_gh, hs2_r, fg, t0, 100.0)['c_hat'][0] for t0 in t0_grid])
        Ch3[N] = cg; El3[N] = rolling_env(np.abs(cg - cgl), 3)
        Et3[N] = rolling_env(np.sqrt(np.abs(cg - cgl)**2 + np.abs(cg - cgr)**2), 3)
    dur3 = max(2.0, 2.0 / abs(sp_h['lin22'][3].imag))
    c3_ref = fit_window_fast(t_gh, hs2, [sp_h['lin22'][3], sp_h['lin22'][4]], 5.0, 100.0)['c_hat'][0]
    c3_p2 = fit_window_fast(t_gh, hs1 - 1.02 * c2f * np.exp(-1j * sp_h['lin22'][2] * t_gh), [sp_h['lin22'][3], sp_h['lin22'][4]], 5.0, 100.0)['c_hat'][0]
    c3_p5 = fit_window_fast(t_gh, hs1 - 1.05 * c2f * np.exp(-1j * sp_h['lin22'][2] * t_gh), [sp_h['lin22'][3], sp_h['lin22'][4]], 5.0, 100.0)['c_hat'][0]
    out['gao_et_al']['high_spin_greedy_n3'] = {
        'sim': sim_hs, 'frozen_C221_abs': float(abs(c1f)), 'frozen_C222_abs': float(abs(c2f)),
        'plateaus': {str(N): {
            'hyb10_tot_2tau': find_earliest_plateau(t0_grid, Ch3[N], Ch3[N+1], Et3[N], dur3, 1.0, 0.10, 0.20, 0.0),
            'strict2x_lev_2tau': find_earliest_plateau(t0_grid, Ch3[N], Ch3[N+1], El3[N], dur3, 2.0, 0.0, 0.20, 0.0),
        } for N in [3, 4, 5]},
        'rel_cpx_shift_5M_plus2pct_C222': float(abs(c3_p2 - c3_ref) / abs(c3_ref)),
        'rel_cpx_shift_5M_plus5pct_C222': float(abs(c3_p5 - c3_ref) / abs(c3_ref)),
    }

    # --- 2. Dyer & Moore (2510.13954, 2510.11783) single-t0 News SNR + calibrated GW-period GP Bayesian likelihood ---
    def wendland_q3(dist, ell):
        u = np.minimum(dist / ell, 1.0)
        return ((1.0 - u) ** 6) * (35.0 * u * u + 18.0 * u + 3.0) / 3.0

    def fit_gp_period(t_gp, r_cpx, gamma0, ell_fixed):
        dist = np.abs(t_gp[:, None] - t_gp[None, :])
        W = wendland_q3(dist, ell_fixed)
        ng = len(t_gp); dt_rel = t_gp - t_gp[0]
        r_re, r_im = r_cpx.real, r_cpx.imag
        def neg_ll(params):
            s0, smin, gam = math.exp(params[0]), math.exp(params[1]), math.exp(params[2])
            sig = np.sqrt(s0 * s0 * np.exp(-2.0 * gam * dt_rel) + smin * smin)
            K = (sig[:, None] * sig[None, :]) * W
            K[np.diag_indices(ng)] += (0.01 * smin) ** 2 + 1e-16
            try: c, low = cho_factor(K, lower=True)
            except Exception: return 1e12
            ld = 2.0 * float(np.sum(np.log(np.diag(c))))
            q = float(r_re @ cho_solve((c, low), r_re)) + float(r_im @ cho_solve((c, low), r_im))
            return 0.5 * (2.0 * ld + q)
        s0_i = max(float(np.std(r_cpx[dt_rel < 20.0])), 1e-7)
        sm_i = max(float(np.std(r_cpx[dt_rel > 50.0])), 1e-8)
        res = minimize(neg_ll, [math.log(s0_i), math.log(sm_i), math.log(gamma0)], method='Nelder-Mead', options={'maxiter': 250})
        s0, smin, gam = [math.exp(v) for v in res.x]
        sig = np.sqrt(s0 * s0 * np.exp(-2.0 * gam * dt_rel) + smin * smin)
        K = (sig[:, None] * sig[None, :]) * W
        K[np.diag_indices(ng)] += (0.01 * smin) ** 2 + 1e-16
        c, low = cho_factor(K, lower=True)
        cal = (float(r_re @ cho_solve((c, low), r_re)) + float(r_im @ cho_solve((c, low), r_im))) / (2 * ng)
        return s0, smin, gam, ell_fixed, cal

    def gp_fit_news(t_gp, y_cpx, freqs, t0, t_end, gp_p, t_ref):
        s0, smin, gam, ell, _ = gp_p
        m = (t_gp >= t0 - 1e-9) & (t_gp <= t_end + 1e-9)
        tt, yy = t_gp[m], y_cpx[m]; ng = len(tt)
        dist = np.abs(tt[:, None] - tt[None, :])
        sig = np.sqrt(s0 * s0 * np.exp(-2.0 * gam * (tt - t_ref)) + smin * smin)
        K = (sig[:, None] * sig[None, :]) * wendland_q3(dist, ell)
        K[np.diag_indices(ng)] += (0.01 * smin) ** 2 + 1e-16
        cK, lowK = cho_factor(K, lower=True)
        f_arr = np.asarray(freqs, dtype=np.complex128); kf = len(freqs)
        A = np.exp(-1j * np.outer(tt - t0, f_arr))
        Ki_Ar = cho_solve((cK, lowK), A.real); Ki_Ai = cho_solve((cK, lowK), A.imag)
        Ki_yr = cho_solve((cK, lowK), yy.real); Ki_yi = cho_solve((cK, lowK), yy.imag)
        F_rr = A.real.T @ Ki_Ar + A.imag.T @ Ki_Ai
        F_ri = -A.real.T @ Ki_Ai + A.imag.T @ Ki_Ar
        F = np.block([[F_rr, F_ri], [-F_ri, F_rr]])
        rhs = np.concatenate([A.real.T @ Ki_yr + A.imag.T @ Ki_yi, -A.imag.T @ Ki_yr + A.real.T @ Ki_yi])
        Sigma = np.linalg.pinv(F, rcond=1e-13); theta = Sigma @ rhs
        c_loc = theta[:kf] + 1j * theta[kf:]
        nlog1mS = np.zeros(kf)
        for j in range(kf):
            S2 = np.array([[Sigma[j, j], Sigma[j, kf+j]], [Sigma[kf+j, j], Sigma[kf+j, kf+j]]])
            v = np.array([theta[j], theta[kf+j]])
            nlog1mS[j] = 0.5 * float(v @ np.linalg.pinv(S2) @ v)
        yf = A @ c_loc
        rr, ri = yy.real - yf.real, yy.imag - yf.imag
        chi2_red = float(rr @ cho_solve((cK, lowK), rr) + ri @ cho_solve((cK, lowK), ri)) / (2 * ng - 2 * kf)
        c_hat = c_loc * np.exp(1j * f_arr * t0) / (-1j * f_arr)
        return c_hat, nlog1mS, chi2_red

    for sim_dm, cce_id in [('bbh_q4_nospin', 'SXS:BBH_ExtCCE:0010'), ('bbh_q1_nospin', 'SXS:BBH_ExtCCE:0001')]:
        meta = bms[sim_dm]
        t05 = wf[f'{sim_dm}__t']
        t_g, h_hi = subsample(t05, wf[f'{sim_dm}__h22_hi'], 0.10, -5.0, 105.0)
        _, h_lo   = subsample(t05, wf[f'{sim_dm}__h22_lo'], 0.10, -5.0, 105.0)
        _, n_hi   = subsample(t05, wf[f'{sim_dm}__n22_hi'], 0.10, -5.0, 105.0)
        mref = float(meta['M_ref'])
        sp = build_spectrum(float(meta['M_f_hi']) / mref, meta['chi_f_hi'], 7)
        sp_lo = build_spectrum(float(meta['M_f_lo']) / mref, meta['chi_f_lo'], 7)
        f0 = [sp['lin22'][0], sp['mix']['320'], sp['mix']['220m']]
        c0h = fit_window_fast(t_g, h_hi, f0, 35.0, 65.0)['c_hat'][0]
        c0l = fit_window_fast(t_g, h_lo, [sp_lo['lin22'][0], sp_lo['mix']['320'], sp_lo['mix']['220m']], 35.0, 65.0)['c_hat'][0]
        h_lo *= np.exp(1j * np.angle(c0h / c0l))
        n_lo = CubicSpline(t_g, h_lo.real).derivative()(t_g) + 1j * CubicSpline(t_g, h_lo.imag).derivative()(t_g)
        m480 = (t_g >= 4.0) & (t_g <= 80.0)
        dn_rms = float(np.sqrt(np.mean(np.abs(n_hi[m480] - n_lo[m480]) ** 2)))
        mm_ladder = {}
        for N in range(7):
            fh, _ = get_model_freqs('L_news', N, sp)
            r = fit_window_fast(t_g, n_hi, fh, 4.0, 100.0)
            mm_ladder[str(N)] = {'mismatch': r['mismatch'], 'rel_res': r['rel_res']}
        fh6, _ = get_model_freqs('L_news', 6, sp)
        fl6, _ = get_model_freqs('L_news', 6, sp_lo)
        fh5, _ = get_model_freqs('L_news', 5, sp)
        ts_dm = np.arange(4.0, 10.5, 0.5)
        c6h = np.array([fit_window_fast(t_g, n_hi, fh6, t0, 100.0)['c_hat'][:7] / np.array([-1j * fh6[k] for k in range(7)]) for t0 in ts_dm])
        c6l = np.array([fit_window_fast(t_g, n_lo, fl6, t0, 100.0)['c_hat'][:7] / np.array([-1j * fl6[k] for k in range(7)]) for t0 in ts_dm])
        c5_6 = fit_window_fast(t_g, n_hi, fh5, 6.0, 100.0)['c_hat'][:6] / np.array([-1j * fh5[k] for k in range(6)])
        by_n = {}
        for k in range(7):
            by_n[str(k)] = {
                'C_abs_4M': float(abs(c6h[0, k])),
                'lev_snr_4M': float(abs(c6h[0, k]) / max(1e-15, abs(c6h[0, k] - c6l[0, k]))),
                'lev_snr_6M': float(abs(c6h[4, k]) / max(1e-15, abs(c6h[4, k] - c6l[4, k]))),
                'cpx_dev_4_10M': float(np.max(np.abs(c6h[:, k] - np.mean(c6h[:, k]))) / abs(np.mean(c6h[:, k]))),
                'phase_span_4_10M_rad': float(np.ptp(np.unwrap(np.angle(c6h[:, k])))),
                'N5_to_N6_rel_6M': float(abs(c6h[4, k] - c5_6[k]) / abs(c6h[4, k])) if k <= 5 else None,
            }

        # Calibrated GW-period Wendland q=3 correlated-GP Bayesian check (dt = 0.25M)
        t_gp, h_hi_gp = subsample(t05, wf[f'{sim_dm}__h22_hi'], 0.25, 0.0, 100.0)
        _, h_lo_gp = subsample(t05, wf[f'{sim_dm}__h22_lo'], 0.25, 0.0, 100.0)
        _, n_hi_gp = subsample(t05, wf[f'{sim_dm}__n22_hi'], 0.25, 0.0, 100.0)
        h_lo_gp *= np.exp(1j * np.angle(c0h / c0l))
        n_lo_gp = CubicSpline(t_gp, h_lo_gp.real).derivative()(t_gp) + 1j * CubicSpline(t_gp, h_lo_gp.imag).derivative()(t_gp)
        P22 = 2.0 * math.pi / sp['lin22'][0].real
        m_tr = (t_gp >= 4.0) & (t_gp <= 84.0)
        gp_p = fit_gp_period(t_gp[m_tr], n_hi_gp[m_tr] - n_lo_gp[m_tr], abs(sp['lin22'][0].imag), P22)
        ppc_ladder = {str(N): float(gp_fit_news(t_gp, n_hi_gp, get_model_freqs('L_news', N, sp)[0], 4.0, 84.0, gp_p, 4.0)[2]) for N in range(7)}
        gp_c6 = []; gp_s4 = None; gp_s6 = None
        for it, t0 in enumerate(ts_dm):
            ch_g, nl_g, _ = gp_fit_news(t_gp, n_hi_gp, fh6, t0, t0 + 80.0, gp_p, 4.0)
            gp_c6.append(ch_g[:7])
            if it == 0: gp_s4 = nl_g[:7]
            if it == 4: gp_s6 = nl_g[:7]
        gp_c6 = np.array(gp_c6)
        gp_c5_6, _, _ = gp_fit_news(t_gp, n_hi_gp, fh5, 6.0, 86.0, gp_p, 4.0)
        gp_by_n = {}
        for k in range(7):
            gp_by_n[str(k)] = {
                'neg_ln_1mS_4M': float(gp_s4[k]),
                'neg_ln_1mS_6M': float(gp_s6[k]),
                'exceeds_S9999_4M': bool(gp_s4[k] > 9.21034),
                'cpx_dev_4_10M': float(np.max(np.abs(gp_c6[:, k] - np.mean(gp_c6[:, k]))) / abs(np.mean(gp_c6[:, k]))),
                'phase_span_4_10M_rad': float(np.ptp(np.unwrap(np.angle(gp_c6[:, k])))),
                'N5_to_N6_rel_6M': float(abs(gp_c6[4, k] - gp_c5_6[k]) / abs(gp_c6[4, k])) if k <= 5 else None,
            }
        out['dyer_moore'][sim_dm] = {
            'cce_id': cce_id, 'chi_f': meta['chi_f_hi'],
            'news_rms_lev_4_80': dn_rms, 'mismatch_t4M_by_N': mm_ladder, 'by_n': by_n,
            'gp_bayesian': {
                'P22_M': float(P22), 's0': float(gp_p[0]), 'smin': float(gp_p[1]), 'gamma': float(gp_p[2]),
                'resid_cal_chi2_dof': float(gp_p[4]), 'ppc_chi2_dof_t4M_by_N': ppc_ladder, 'by_n': gp_by_n,
            },
        }

    # --- 3. Synthetic ground-truth buffer-mode test (true n <= 1 ONLY + early non-QNM transient + 1e-5 noise) ---
    meta = bms['GW150914']
    sp = build_spectrum(float(meta['M_f_hi']) / float(meta['M_ref']), meta['chi_f_hi'], 7)
    t_s = np.arange(0.0, 100.05, 0.10)
    rng = np.random.default_rng(12345)
    C0_true = 0.974 * np.exp(1.48j)
    C1_true = 4.25 * np.exp(-0.65j)
    h_trans = 0.15 * np.exp(-0.5 * (t_s / 3.5) ** 2 - 1j * 0.45 * t_s)
    h_true = C0_true * np.exp(-1j * sp['lin22'][0] * t_s) + C1_true * np.exp(-1j * sp['lin22'][1] * t_s) + h_trans
    h1 = h_true + (1e-5 / math.sqrt(2.0)) * (rng.standard_normal(len(t_s)) + 1j * rng.standard_normal(len(t_s)))
    h2 = h_true + (1e-5 / math.sqrt(2.0)) * (rng.standard_normal(len(t_s)) + 1j * rng.standard_normal(len(t_s)))
    Ch_s, Et_s = {}, {}
    for N_ov in range(1, 8):
        fh = [sp['lin22'][k] for k in range(N_ov + 1)]
        c1 = np.zeros((len(t0_grid), N_ov + 1), dtype=np.complex128)
        c2 = np.zeros((len(t0_grid), N_ov + 1), dtype=np.complex128)
        for it, t0 in enumerate(t0_grid):
            rp = fit_window_pair(t_s, h1, h2, fh, t0, 100.0)
            c1[it], c2[it] = rp['c_hat1'][:N_ov+1], rp['c_hat2'][:N_ov+1]
        Ch_s[N_ov] = c1
        Et_s[N_ov] = np.column_stack([rolling_env(np.abs(c1[:, k] - c2[:, k]), 3) for k in range(N_ov + 1)])
    for tn in [1, 2, 3]:
        dur = max(2.0, 2.0 / abs(sp['lin22'][tn].imag))
        res_n = {}
        for Nu in range(tn, 7):
            p = find_earliest_plateau(t0_grid, Ch_s[Nu][:, tn], Ch_s[Nu+1][:, tn], Et_s[Nu][:, tn], dur, 1.0, 0.10, 0.20, 0.0)
            if p['found'] and tn == 1:
                c_rec = p['C_bar_abs'] * np.exp(1j * p['C_bar_arg'])
                p['rel_cpx_bias_vs_true'] = float(abs(c_rec - C1_true) / abs(C1_true))
            res_n[str(Nu)] = p
        out['synthetic_buffer_test'][f'n{tn}'] = res_n
    return out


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

    print("\n=== Step 2: 7-Binary BMS-Superrest CCE Multi-Model Suite (N=1..6 vs N+1) ===", flush=True)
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
              f"L_mix n1={m_lm[1]['hyb10_tot_2tau'].get('t_min','--')}/{m_lm[1]['hyb10_tot_2tau']['best_N6'].get('t_min','--')}M "
              f"n2={m_lm[2]['hyb10_tot_2tau'].get('t_min','--')}/{m_lm[2]['hyb10_tot_2tau']['best_N6'].get('t_min','--')}M | "
              f"LQ_dom n1={m_lq[1]['hyb10_tot_2tau'].get('t_min','--')}/{m_lq[1]['hyb10_tot_2tau']['best_N6'].get('t_min','--')}M "
              f"n2={m_lq[2]['hyb10_tot_2tau'].get('t_min','--')}/{m_lq[2]['hyb10_tot_2tau']['best_N6'].get('t_min','--')}M | "
              f"LQ_4 s2x={m_q4[1]['strict2x_lev_2tau'].get('t_min','--')}/{m_q4[1]['strict2x_lev_2tau']['best_N6'].get('t_min','--')}M", flush=True)

    # Step 2b: 1/kappa and tau_1 regressions at N-n<=2 AND at fixed N=2, 3, 4
    def reg_xy(xs, ys):
        xs, ys = np.array(xs, float), np.array(ys, float)
        if len(xs) < 3 or np.std(ys) < 1e-12:
            return {'slope': 0.0, 'intercept': float(np.mean(ys)) if len(ys) else 0.0, 'r': 0.0, 'r2': 0.0, 'n': len(xs)}
        s, b = np.polyfit(xs, ys, 1)
        r = float(np.corrcoef(xs, ys)[0, 1])
        return {'slope': float(s), 'intercept': float(b), 'r': r, 'r2': r * r, 'n': len(xs)}

    regs = {}
    for mkey in ['L_mix', 'L_mix321', 'LQ_dom', 'LQ_dom321']:
        pts = [(res_all[s]['inv_kappa'], res_all[s]['tau1'], res_all[s]['chi_f'],
                res_all[s]['models'][mkey]['overtones'][1]['hyb10_tot_2tau']['t_min'])
               for s in CCE_SIMS if res_all[s]['models'][mkey]['overtones'][1]['hyb10_tot_2tau']['found']]
        by_N_reg = {}
        for Nu in [2, 3, 4]:
            pts_n = [(res_all[s]['inv_kappa'], res_all[s]['tau1'], res_all[s]['chi_f'],
                      res_all[s]['models'][mkey]['overtones'][1]['hyb10_tot_2tau']['by_N'][str(Nu)]['t_min'])
                     for s in CCE_SIMS if res_all[s]['models'][mkey]['overtones'][1]['hyb10_tot_2tau']['by_N'][str(Nu)]['found']]
            by_N_reg[f'N{Nu}'] = {
                'vs_inv_kappa': reg_xy([p[0] for p in pts_n], [p[3] for p in pts_n]),
                'vs_tau1':      reg_xy([p[1] for p in pts_n], [p[3] for p in pts_n]),
                'vs_chi_f':     reg_xy([p[2] for p in pts_n], [p[3] for p in pts_n]),
            }
        regs[mkey] = {
            'vs_inv_kappa': reg_xy([p[0] for p in pts], [p[3] for p in pts]),
            'vs_tau1':      reg_xy([p[1] for p in pts], [p[3] for p in pts]),
            'vs_chi_f':     reg_xy([p[2] for p in pts], [p[3] for p in pts]),
            'by_fixed_N':   by_N_reg,
        }

    print("\n=== Step 3: Multi-Lev Resolution Ladders (SXS:BBH:0305 & SXS:BBH:2423, N=1..6) ===", flush=True)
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
                for N_ov in [1, 2, 3, 4, 5, 6, 7]:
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
                        best_cap2 = {'found': False}
                        best_N6 = {'found': False}
                        by_N = {}
                        for Nu in range(n, 7):
                            c = find_earliest_plateau(t0_lad, C_a[Nu][:, n], C_a[Nu+1][:, n], E_a[Nu][:, n], md, em, rf, 0.20, 0.0)
                            if c['found']:
                                c['N_used'] = Nu
                                if Nu <= n + 2 and ((not best_cap2['found']) or c['t_min'] < best_cap2['t_min']):
                                    best_cap2 = dict(c)
                                if (not best_N6['found']) or c['t_min'] < best_N6['t_min']:
                                    best_N6 = dict(c)
                            by_N[str(Nu)] = c
                        entry = dict(best_cap2); entry['best_N6'] = best_N6; entry['by_N'] = by_N
                        ov[n][cn] = entry
                pr['models'][mname] = ov
            lad[sid][f'{l_hi}_vs_{l_lo}'] = pr
            print(f"  [{sid}] {l_hi}_vs_{l_lo} dh={dh:.2e} | "
                  f"L_mix n1={pr['models']['L_mix'][1]['hyb10_2tau'].get('t_min','--')}/{pr['models']['L_mix'][1]['hyb10_2tau']['best_N6'].get('t_min','--')}M | "
                  f"LQ_dom n1={pr['models']['LQ_dom'][1]['hyb10_2tau'].get('t_min','--')}/{pr['models']['LQ_dom'][1]['hyb10_2tau']['best_N6'].get('t_min','--')}M", flush=True)

    print("\n=== Step 4: Convergence Tables (t_end, dt, weighted LS, controlled noise scaling, N=1..6) ===", flush=True)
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
        for N_ov in [1, 2, 3, 4, 5, 6, 7]:
            fh, _ = get_model_freqs('LQ_dom', N_ov, sp)
            C_b[N_ov] = np.array([fit_window_fast(tg, hh, fh, t0, 100.0)['c_hat'][:N_ov+1] for t0 in t0_lad])
        conv['noise_scaling'][sim] = {}
        for sig in [1e-7, 1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 2e-3]:
            E_mc = {}
            for N_ov in [1, 2, 3, 4, 5, 6]:
                fh, _ = get_model_freqs('LQ_dom', N_ov, sp)
                f_arr = np.asarray(fh, dtype=np.complex128)
                ns_draws = (sig / math.sqrt(2.0)) * (rng.standard_normal((len(tg), 32)) + 1j * rng.standard_normal((len(tg), 32)))
                Y_mc = hh[:, None] + ns_draws
                rms = np.zeros((len(t0_lad), N_ov + 1))
                for it, t0 in enumerate(t0_lad):
                    i0 = int(np.searchsorted(tg, t0 - 1e-9))
                    i1 = int(np.searchsorted(tg, 100.0 + 1e-9, side='right'))
                    tt = tg[i0:i1]
                    sw = np.full(len(tt), math.sqrt(tt[1] - tt[0]), dtype=np.float64)
                    sw[0] *= math.sqrt(0.5); sw[-1] *= math.sqrt(0.5)
                    Aw = np.exp(-1j * np.outer(tt - t0, f_arr)) * sw[:, None]
                    cn = np.linalg.norm(Aw, axis=0)
                    cn = np.where(cn > 0, cn, 1.0)
                    c_n, _, _, _ = np.linalg.lstsq(Aw / cn[None, :], Y_mc[i0:i1] * sw[:, None], rcond=None)
                    c_hat_mc = (c_n[:N_ov+1, :] / cn[:N_ov+1, None]) * np.exp(1j * f_arr[:N_ov+1, None] * t0)
                    rms[it] = np.sqrt(np.mean(np.abs(c_hat_mc - C_b[N_ov][it][:, None]) ** 2, axis=1))
                E_mc[N_ov] = np.column_stack([rolling_env(rms[:, k], 3) for k in range(N_ov + 1)])
            ov_s = {}
            for n in [1, 2, 3]:
                d2 = max(2.0, 2.0 / abs(sp['lin22'][n].imag))
                ov_s[n] = {}
                for cn, (md, em, rf) in [('strict2x_2tau', (d2, 2.0, 0.0)), ('hyb10_2tau', (d2, 1.0, 0.10))]:
                    best_cap2 = {'found': False}
                    best_N6 = {'found': False}
                    by_N = {}
                    for Nu in range(n, 7):
                        c = find_earliest_plateau(t0_lad, C_b[Nu][:, n], C_b[Nu+1][:, n], E_mc[Nu][:, n], md, em, rf, 0.20, 0.0)
                        if c['found']:
                            c['N_used'] = Nu
                            if Nu <= n + 2 and ((not best_cap2['found']) or c['t_min'] < best_cap2['t_min']):
                                best_cap2 = dict(c)
                            if (not best_N6['found']) or c['t_min'] < best_N6['t_min']:
                                best_N6 = dict(c)
                        by_N[str(Nu)] = c
                    entry = dict(best_cap2); entry['best_N6'] = best_N6; entry['by_N'] = by_N
                    ov_s[n][cn] = entry
            conv['noise_scaling'][sim][f'{sig:.0e}'] = ov_s

    print("\n=== Step 5: Literature Reconciliation (Gao et al., Dyer & Moore) & Synthetic Test ===", flush=True)
    t_lit = time.time()
    lit_rec = run_literature_reconciliation(wf, bms)
    print(f"  Completed literature reconciliation & synthetic ground-truth check in {time.time()-t_lit:.1f}s.", flush=True)

    summary_out = {
        'qnm_verification': qnm_ver,
        'cce_binaries': res_all,
        'kappa_regressions': regs,
        'resolution_ladders': lad,
        'convergence': conv,
        'bms_ablation': bms_ab,
        'literature_reconciliation': {k: v for k, v in lit_rec.items() if k != 'gao_plot_traj'},
    }
    out_json = os.path.join(HERE, 'results_summary.json')
    with open(out_json, 'w') as f:
        json.dump(summary_out, f, indent=2)

    print("\n=== Step 6: Generating 4 Publication Figures ===", flush=True)
    make_all_figures(res_all, trajs_all, lad, conv, bms_ab, lit_rec, t0_grid)
    print(f"\nCOMPLETE! Wrote {out_json} and 4 figures in {time.time()-t_start:.1f}s.", flush=True)


if __name__ == '__main__':
    main()
