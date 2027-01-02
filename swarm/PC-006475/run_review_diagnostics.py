"""
run_review_diagnostics.py — Comprehensive, low-memory (<2 GB RAM) diagnostic suite
addressing all three Review Round 2 open points for PC-006475:

  (1) Point 1 (DESI DR2 D1_ap vs. D2_pm1 counterfactual & binary-prior decomposition):
      Decomposes the drop from D0_fig10 to D1_ap to D2_pm1 on M0 and M2-M4 into Bin 1 vs.
      Bin 2 shifts, truncation at 1.604 km/s, and binary-dispersion uncertainty width
      sigma_bin = 2.6 +/- {1.3, 0.8, 0.5, fixed}.

  (2) Point 2 (Digitized 1.604 km/s histogram-edge, smooth 15-bin fits, & exact finite-eps ABC):
      Identifies 1.604 km/s as the leftmost bin edge of the 15-bin digitized Nibauer et al.
      (2026) Fig. 10 middle-bin histogram; tests a 9-variant left-tail ladder (Gaussian,
      exponential, uniform across delta = 1e-4 to 1.36e-2) plus smooth 15-bin continuous
      fits (skew-normal, Weibull) across static (A0, C2, M0) and evolved-CDM (J1b-J3, M2-M4)
      cells; and evaluates exact zero-variance finite-epsilon rejection ABC (eps = 0.30, 0.50 km/s)
      via exact 3D-ball partition-of-unity quadrature on A0, M0, J1b, and M2.

  (3) Point 3 (Observed bin order, controlled 2x2 dissolution-time factorial, & epoch split):
      Evaluates both bin-order-averaged (permute_bins=True) and observed-bin-order
      (permute_bins=False) posteriors across all production cells; runs a matched 2x2
      factorial in (p20, m21) x (t_diss = -500, -200 Myr) over {5.0, 8.0} Gyr x {2e4, 1e5} M_sun;
      and decomposes CTRL_H1_p20_td500 vs. CTRL_H1_m21_td500 per bin into (a) unperturbed H1
      host+LMC baseline, (b) early subhalo encounters (t_imp < -2 Gyr), and (c) late subhalo
      encounters (t_imp >= -2 Gyr).

Writes deterministic JSON output to data/review_diagnostics.json.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 run_review_diagnostics.py
"""
import os
import sys
import json
import time
import gc
import numpy as np
from numba import njit, prange
from scipy.optimize import minimize
from scipy.stats import skewnorm, weibull_min

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import gd1_physics as gp
import adjoint_engine as ae
import prepare_desi_data as pdd
import run_static_control as rsc

DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
OUT_JSON = os.path.join(DATA_DIR, 'review_diagnostics.json')


# =============================================================================
# 1. TAIL VARIANTS, SMOOTH 15-BIN FITS, & POINT 1 COUNTERFACTUAL POSTERIORS
# =============================================================================
def build_tail_variants(obs_grid, obs_dict):
    """
    Construct Bin 1 (middle bin) posterior variants that preserve the exact digitized
    D0_fig10 histogram on [1.604, 7.288] km/s (and Bins 0, 2 unchanged) while
    replacing the zero below the 1.604 km/s left histogram edge with controlled
    nonzero tails of specified probability mass delta = P_Bin1(sigma < 1.604),
    plus smooth 15-bin continuous fits (skew-normal and Weibull).
    """
    base_d0 = obs_dict['D0_fig10'].copy()
    p1_orig = base_d0[1].copy()
    p1_orig /= np.trapezoid(p1_orig, obs_grid)

    edge = 1.604
    m_lo = obs_grid < edge
    x_lo = obs_grid[m_lo]

    mu_g, sig_g = 4.758, 1.111
    g_raw = np.exp(-0.5 * ((x_lo - mu_g) / sig_g) ** 2)
    g_cont_scale = 0.0246 / np.exp(-0.5 * ((1.7935 - mu_g) / sig_g) ** 2)
    g_cont_raw = g_cont_scale * g_raw
    delta_gcont = float(np.trapezoid(g_cont_raw, x_lo) / (1.0 + np.trapezoid(g_cont_raw, x_lo)))

    edges1, heights1 = pdd.FIG10_HIST[1]
    centers1 = 0.5 * (edges1[:-1] + edges1[1:])
    slope_e, int_e = np.polyfit(centers1[:4], np.log(heights1[:4]), 1)
    e_cont_raw = np.exp(int_e + slope_e * x_lo)
    delta_econt = float(np.trapezoid(e_cont_raw, x_lo) / (1.0 + np.trapezoid(e_cont_raw, x_lo)))

    def make_variant(shape_lo, target_delta):
        p3 = base_d0.copy()
        p1 = p1_orig.copy()
        if target_delta > 0.0:
            area_lo = float(np.trapezoid(shape_lo, x_lo))
            p1 = (1.0 - target_delta) * p1
            p1[m_lo] = target_delta * (shape_lo / area_lo)
        p1 /= np.trapezoid(p1, obs_grid)
        p3[1] = p1
        return p3

    variants, meta = {}, {}
    specs = [
        ('D0_fig10',        None,               0.0,         'Digitized Fig. 10 histogram (hard zero < 1.604 km/s)'),
        ('D0_f10_g1e-4',    g_raw,              1e-4,        'Gaussian left tail (sig=1.111), P(<1.604) = 1e-4 (0.01%)'),
        ('D0_f10_g5e-4',    g_raw,              5e-4,        'Gaussian left tail (sig=1.111), P(<1.604) = 5e-4 (0.05%)'),
        ('D0_f10_g1e-3',    g_raw,              1e-3,        'Gaussian left tail (sig=1.111), P(<1.604) = 1e-3 (0.10%)'),
        ('D0_f10_g2p5e-3',  g_raw,              2.5e-3,      'Gaussian left tail (sig=1.111), P(<1.604) = 2.5e-3 (0.25%)'),
        ('D0_f10_gcont',    g_cont_raw,         delta_gcont, 'Continuous Gaussian continuation anchored to lowest bin (sig=1.111)'),
        ('D0_f10_e1e-3',    e_cont_raw,         1e-3,        'Exponential left tail (lowest-4-bin slope), P(<1.604) = 1e-3 (0.10%)'),
        ('D0_f10_econt',    e_cont_raw,         delta_econt, 'Continuous exponential continuation of lowest 4 bins'),
        ('D0_f10_u1e-3',    np.ones_like(x_lo), 1e-3,        'Uniform floor on [0, 1.604), P(<1.604) = 1e-3 (0.10%)'),
    ]
    for name, shp, delt, desc in specs:
        p3 = make_variant(shp, delt)
        variants[name] = p3
        p1 = p3[1]
        meta[name] = {
            'description': desc,
            'P_lt_1p604': round(float(np.trapezoid(p1[m_lo], x_lo)), 6),
            'p_at_1p2': round(float(np.interp(1.2, obs_grid, p1)), 6),
            'p_at_1p5': round(float(np.interp(1.5, obs_grid, p1)), 6),
            'p_at_1p604_minus': round(float(p1[m_lo][-1]), 6),
            'bin1_summary': pdd.posterior_summary(obs_grid, p1),
        }

    # Smooth 15-bin continuous parametric fits to Fig. 10 Bin 1 (no artificial edge jump)
    def bin_avgs(pdf_func):
        avgs = np.empty(len(heights1))
        for j in range(len(heights1)):
            xs = np.linspace(edges1[j], edges1[j + 1], 17)
            xs = 0.5 * (xs[:-1] + xs[1:])
            avgs[j] = np.mean(pdf_func(xs))
        return avgs

    def sn_loss(th):
        a, loc, sc = th
        if sc <= 0.1 or abs(a) > 20:
            return 1e9
        Z = 1.0 - skewnorm.cdf(0.0, a, loc=loc, scale=sc)
        if Z < 1e-6:
            return 1e9
        return float(np.sum((bin_avgs(lambda x: skewnorm.pdf(x, a, loc=loc, scale=sc) / Z) - heights1) ** 2))
    r_sn = minimize(sn_loss, [-2.0, 5.5, 1.3], method='Nelder-Mead', options={'maxiter': 5000})
    a_sn, loc_sn, sc_sn = r_sn.x
    p1_sn = skewnorm.pdf(obs_grid, a_sn, loc=loc_sn, scale=sc_sn) / (1.0 - skewnorm.cdf(0.0, a_sn, loc=loc_sn, scale=sc_sn))
    p1_sn /= np.trapezoid(p1_sn, obs_grid)

    def wb_loss(th):
        c, sc = th
        if c <= 0.5 or sc <= 0.5:
            return 1e9
        return float(np.sum((bin_avgs(lambda x: weibull_min.pdf(x, c, loc=0.0, scale=sc)) - heights1) ** 2))
    r_wb = minimize(wb_loss, [5.0, 5.0], method='Nelder-Mead', options={'maxiter': 5000})
    c_wb, sc_wb = r_wb.x
    p1_wb = weibull_min.pdf(obs_grid, c_wb, loc=0.0, scale=sc_wb)
    p1_wb /= np.trapezoid(p1_wb, obs_grid)

    for name, p1, rms, desc in [
        ('D0_f10_skewnorm', p1_sn, float(np.sqrt(r_sn.fun / len(heights1))),
         f'Smooth 15-bin skew-normal fit (a={a_sn:.3f}, loc={loc_sn:.3f}, sc={sc_sn:.3f})'),
        ('D0_f10_weibull',  p1_wb, float(np.sqrt(r_wb.fun / len(heights1))),
         f'Smooth 15-bin Weibull fit (c={c_wb:.3f}, sc={sc_wb:.3f})'),
    ]:
        p3 = base_d0.copy(); p3[1] = p1
        variants[name] = p3
        meta[name] = {
            'description': desc,
            'bin_rms_err': round(rms, 5),
            'P_lt_1p604': round(float(np.trapezoid(p1[m_lo], x_lo)), 6),
            'p_at_1p2': round(float(np.interp(1.2, obs_grid, p1)), 6),
            'p_at_1p5': round(float(np.interp(1.5, obs_grid, p1)), 6),
            'bin1_summary': pdd.posterior_summary(obs_grid, p1),
        }

    for ref_k, desc in [
        ('D0_nib26', 'Round-1 split-normal approximation (shifts Bin 1/2 medians -0.3 km/s + Gaussian tail)'),
        ('D1_ap',    'DESI DR2 thin spatial aperture (N=386, no PM cocoon cut)'),
        ('D2_pm1',   'DESI DR2 thin aperture + velocity-blind |dpm1|<1.0 mas/yr cocoon cut (N=364)'),
    ]:
        p3 = obs_dict[ref_k]
        variants[ref_k] = p3
        p1 = p3[1] / np.trapezoid(p3[1], obs_grid)
        meta[ref_k] = {
            'description': desc,
            'P_lt_1p604': round(float(np.trapezoid(p1[m_lo], x_lo)), 6),
            'p_at_1p2': round(float(np.interp(1.2, obs_grid, p1)), 6),
            'p_at_1p5': round(float(np.interp(1.5, obs_grid, p1)), 6),
            'bin1_summary': pdd.posterior_summary(obs_grid, p1),
        }

    return variants, meta


def build_point1_counterfactuals(obs_grid, obs_dict):
    """Counterfactual posteriors decomposing D0_fig10 -> D1_ap -> D2_pm1."""
    d0 = obs_dict['D0_fig10']; d1 = obs_dict['D1_ap']; d2 = obs_dict['D2_pm1']
    d1_nb = obs_dict['D1_ap_nobin']; d2_nb = obs_dict['D2_pm1_nobin']
    cf = {}
    p = d0.copy(); p[1] = d1[1]; cf['D0_swap_D1_bin1'] = p
    p = d0.copy(); p[2] = d1[2]; cf['D0_swap_D1_bin2'] = p
    p = d0.copy(); p[1] = d1[1]; p[2] = d1[2]; cf['D0_swap_D1_bin12'] = p
    for tag, arr in [('D1_ap_trunc1604', d1), ('D2_pm1_trunc1604', d2)]:
        p = arr.copy()
        p1 = np.where(obs_grid >= 1.604, p[1], 0.0)
        p1 /= np.trapezoid(p1, obs_grid)
        p[1] = p1
        cf[tag] = p
    for sig_tag, slo, shi in [('sbin_2p6_pm0p8', 0.8, 0.8), ('sbin_2p6_pm0p5', 0.5, 0.5), ('sbin_2p6_fixed', 0.05, 0.05)]:
        for dtag, nb_arr in [('D1_ap', d1_nb), ('D2_pm1', d2_nb)]:
            p3 = np.empty_like(nb_arr)
            for b in range(3):
                p3[b] = pdd.marginalize_binary_dispersion(nb_arr[b], obs_grid, mu_bin=2.6, slo_bin=slo, shi_bin=shi)
            cf[f'{dtag}_{sig_tag}'] = p3
    meta = {}
    m_lo = obs_grid < 1.604
    for k, arr in cf.items():
        p1 = arr[1] / np.trapezoid(arr[1], obs_grid)
        meta[k] = {
            'P_lt_1p604': round(float(np.trapezoid(p1[m_lo], obs_grid[m_lo])), 6),
            'bin1_summary': pdd.posterior_summary(obs_grid, p1),
        }
    return cf, meta


# =============================================================================
# 2. EXACT ZERO-VARIANCE FINITE-EPSILON REJECTION ABC (3D-BALL QUADRATURE)
# =============================================================================
_G1_9 = np.linspace(-1.0 + 1.0 / 9.0, 1.0 - 1.0 / 9.0, 9)
_UNIT_BALL_PTS = np.ascontiguousarray(
    np.array([[x, y, z] for x in _G1_9 for y in _G1_9 for z in _G1_9 if x*x + y*y + z*z <= 1.0], dtype=np.float64)
)


@njit(parallel=True, fastmath=False)
def _exact_finite_eps_abc_nb(sv, valid, obs_grid, pdf3, eps, ball_pts, permute_bins):
    """
    Exact deterministic partition-of-unity 3D-ball quadrature for Nibauer+26 Sec. III.3
    finite-epsilon rejection ABC acceptance probability:
      w_i(eps) = Pr_{s ~ P(.|D)}( min_{pi} ||sv[i, pi] - s||_2 < eps ).
    Zero tail sparsity even for delta = 1e-4; converges to exact RB as eps -> 0 (rel err 0.08% at eps=0.02).
    """
    N = sv.shape[0]; K = ball_pts.shape[0]; G = obs_grid.shape[0]
    g0 = obs_grid[0]; g1 = obs_grid[G - 1]
    inv_dg = (G - 1) / (g1 - g0)
    perms = np.array([[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]], dtype=np.int64)
    n_p = 6 if permute_bins else 1
    eps2 = eps * eps
    vol_w = (4.0 / 3.0) * np.pi * (eps ** 3) / K
    out = np.zeros(N, dtype=np.float64)
    for i in prange(N):
        if not valid[i]:
            continue
        v0 = sv[i, 0]; v1 = sv[i, 1]; v2 = sv[i, 2]
        acc = 0.0
        for pi in range(n_p):
            p0 = perms[pi, 0]; p1 = perms[pi, 1]; p2 = perms[pi, 2]
            c0 = v0 if p0 == 0 else (v1 if p0 == 1 else v2)
            c1 = v0 if p1 == 0 else (v1 if p1 == 1 else v2)
            c2 = v0 if p2 == 0 else (v1 if p2 == 1 else v2)
            for k in range(K):
                s0 = c0 + eps * ball_pts[k, 0]
                s1 = c1 + eps * ball_pts[k, 1]
                s2 = c2 + eps * ball_pts[k, 2]
                if s0 < g0 or s1 < g0 or s2 < g0 or s0 >= g1 or s1 >= g1 or s2 >= g1:
                    continue
                u0 = (s0 - g0) * inv_dg; i0 = int(u0); f0 = u0 - i0
                q0 = pdf3[0, i0] * (1.0 - f0) + pdf3[0, i0 + 1] * f0
                if q0 <= 0.0: continue
                u1 = (s1 - g0) * inv_dg; i1 = int(u1); f1 = u1 - i1
                q1 = pdf3[1, i1] * (1.0 - f1) + pdf3[1, i1 + 1] * f1
                if q1 <= 0.0: continue
                u2 = (s2 - g0) * inv_dg; i2 = int(u2); f2 = u2 - i2
                q2 = pdf3[2, i2] * (1.0 - f2) + pdf3[2, i2 + 1] * f2
                if q2 <= 0.0: continue
                mult = 0
                for pj in range(n_p):
                    q_0 = perms[pj, 0]; q_1 = perms[pj, 1]; q_2 = perms[pj, 2]
                    d0 = (v0 if q_0 == 0 else (v1 if q_0 == 1 else v2)) - s0
                    d1 = (v0 if q_1 == 0 else (v1 if q_1 == 1 else v2)) - s1
                    d2 = (v0 if q_2 == 0 else (v1 if q_2 == 1 else v2)) - s2
                    if d0*d0 + d1*d1 + d2*d2 < eps2:
                        mult += 1
                if mult > 0:
                    acc += (q0 * q1 * q2) / mult
        out[i] = acc * vol_w
    return out


def eval_exact_finite_eps_abc(
    sv_c, sw_c, cn_c, cu_c,
    sv_1c, sw_1c, cn_1c, cu_1c, pr_1c,
    sv_2, sw_2, cn_2, cu_2, pr_2,
    obs_grid, pdf3, ref_profile, eps_list=(0.30, 0.50), permute_bins=True
):
    p3 = np.ascontiguousarray(pdf3 / np.maximum(np.trapezoid(pdf3, obs_grid, axis=1)[:, None], 1e-30))
    def get_valid(sv, sw, cn, cu):
        w_stat = np.sqrt(np.mean(sw * sw, axis=1))
        cnt_ok = np.all(cn >= 0.30 * cu, axis=1) & (np.min(cn, axis=1) >= 10)
        return np.all(sv >= 0.0, axis=1) & (w_stat < 0.75) & cnt_ok
    vc = get_valid(sv_c, sw_c, cn_c, cu_c)
    v1 = get_valid(sv_1c, sw_1c, cn_1c, cu_1c)
    v2 = get_valid(sv_2, sw_2, cn_2, cu_2)
    Ar1 = 10.0 ** pr_1c['log_ar_dec'][:, 0]
    m_cmp = (Ar1 <= 0.35) & (pr_1c['norm'] >= 0.7) & (pr_1c['norm'] <= 1.4)
    out = {}
    for eps in eps_list:
        wc = _exact_finite_eps_abc_nb(sv_c, vc, obs_grid, p3, eps, _UNIT_BALL_PTS, permute_bins)
        w1 = _exact_finite_eps_abc_nb(sv_1c, v1, obs_grid, p3, eps, _UNIT_BALL_PTS, permute_bins)
        w2 = _exact_finite_eps_abc_nb(sv_2, v2, obs_grid, p3, eps, _UNIT_BALL_PTS, permute_bins)
        bf = float(np.mean(w1[m_cmp]) / max(np.mean(wc), 1e-30))
        w1_cn = np.where((pr_1c['norm'] >= 0.7) & (pr_1c['norm'] <= 1.4), w1, 0.0)
        q1 = ae.weighted_quantile(Ar1, w1_cn, [0.50, 0.68, 0.95])
        m2_68 = [round(ae.ar_to_c_m2_at_M200(10.0**lM, ae.weighted_quantile(10.0**pr_2['log_ar_dec'][:, di], w2, [0.68])[0], ref_profile), 1)
                 for di, lM in enumerate([5, 6, 7])]
        ws = float(np.sum(w2)); wsq = float(np.sum(w2 * w2))
        out[f'eps_{eps:.2f}'] = {
            'BF': round(bf, 4),
            'M1c_cn_q50_68_95': [round(float(x), 4) for x in q1],
            'M2_68LL': m2_68,
            'ESS2': round((ws * ws / wsq) if wsq > 0 else 0.0, 1),
        }
    return out


# =============================================================================
# 3. EVALUATION & LOW-MEMORY STREAMING SIMULATORS
# =============================================================================
def eval_single_dataset(
    sv_c, sw_c, cn_c, cu_c,
    sv_1c, sw_1c, cn_1c, cu_1c, pr_1c,
    sv_2, sw_2, cn_2, cu_2, pr_2,
    obs_grid, pdf3, ref_profile,
    permute_bins=True, w_max=0.75, width_mode='rms', literal_cnt=False
):
    rng = np.random.default_rng(2026)
    cu_c_use = None if literal_cnt else cu_c
    cu_1_use = None if literal_cnt else cu_1c
    cu_2_use = None if literal_cnt else cu_2

    ev_c = ae.evaluate_abc_and_exact(sv_c, sw_c, cn_c, obs_grid, pdf3,
                                     w_max=w_max, permute_bins=permute_bins,
                                     width_mode=width_mode, cnt_unpert=cu_c_use, rng=rng)
    ev_1c = ae.evaluate_abc_and_exact(sv_1c, sw_1c, cn_1c, obs_grid, pdf3,
                                      w_max=w_max, permute_bins=permute_bins,
                                      width_mode=width_mode, cnt_unpert=cu_1_use, rng=rng)
    ev_2 = ae.evaluate_abc_and_exact(sv_2, sw_2, cn_2, obs_grid, pdf3,
                                     w_max=w_max, permute_bins=permute_bins,
                                     width_mode=width_mode, cnt_unpert=cu_2_use, rng=rng)

    Ar_1c = 10.0 ** pr_1c['log_ar_dec'][:, 0]
    m_cmp = (Ar_1c <= 0.35) & (pr_1c['norm'] >= 0.7) & (pr_1c['norm'] <= 1.4)
    w_cmp = float(np.mean(ev_1c['w_rb'][m_cmp])) if np.any(m_cmp) else np.nan
    bf = float(w_cmp / max(ev_c['mean_w_rb'], 1e-30))

    w_1c_cn = np.where((pr_1c['norm'] >= 0.7) & (pr_1c['norm'] <= 1.4), ev_1c['w_rb'], 0.0)
    q1_cn = ae.weighted_quantile(Ar_1c, w_1c_cn, [0.50, 0.68, 0.95])
    q1_all = ae.weighted_quantile(Ar_1c, ev_1c['w_rb'], [0.50, 0.68, 0.95])

    m2_68, m2_95 = [], []
    for di, lM in enumerate([5, 6, 7]):
        ar2 = 10.0 ** pr_2['log_ar_dec'][:, di]
        q2 = ae.weighted_quantile(ar2, ev_2['w_rb'], [0.68, 0.95])
        m2_68.append(round(ae.ar_to_c_m2_at_M200(10.0 ** lM, q2[0], ref_profile), 1))
        m2_95.append(round(ae.ar_to_c_m2_at_M200(10.0 ** lM, q2[1], ref_profile), 1))

    return {
        'BF': round(bf, 4),
        'M1c_cn_q50_68_95': [round(float(x), 4) for x in q1_cn],
        'M1c_all_q50_68_95': [round(float(x), 4) for x in q1_all],
        'M2_68LL': m2_68,
        'M2_95LL': m2_95,
        'ESS_cdm': round(float(ev_c['ess_rb']), 1),
        'ESS1': round(float(ev_1c['ess_rb']), 1),
        'ESS2': round(float(ev_2['ess_rb']), 1),
        'cdm_mean_w': float(ev_c['mean_w_rb']),
    }


def summarize_per_bin_cdm(sv_c, sw_c, w_max=0.75):
    w_rms = np.sqrt(np.mean(sw_c * sw_c, axis=1))
    max_sv = np.max(sv_c, axis=1)
    out = {
        'max_vr_q50_84_95': [round(float(x), 3) for x in np.percentile(max_sv[max_sv >= 0], [50, 84, 95])],
        'P_max_gt_1p604': round(float(np.mean(max_sv >= 1.604)), 5),
        'P_max_gt_3p6_thin': round(float(np.mean((max_sv > 3.6) & (w_rms < w_max))), 5),
        'rms_w_q50_84': [round(float(x), 3) for x in np.percentile(w_rms[w_rms < 50], [50, 84])],
        'per_bin': {},
    }
    for b, lbl in enumerate(['bin0_-60_-40', 'bin1_-40_-20', 'bin2_-20_0']):
        vb = sv_c[:, b]
        ok = vb >= 0
        out['per_bin'][lbl] = {
            'vr_q50_84_95': [round(float(x), 3) for x in np.percentile(vb[ok], [50, 84, 95])],
            'P_gt_1p604': round(float(np.mean(vb >= 1.604)), 5),
            'P_gt_3p6_thin': round(float(np.mean((vb > 3.6) & (w_rms < w_max))), 5),
        }
    return out


def stream_stripping_diagnostics(base):
    m0 = base['primary_mask']
    p1 = base['phi1'][m0]; p2 = base['phi2'][m0]; vr = base['vgsr'][m0]
    t_strip_gyr = (base['t_age'] - base['strip_step'][m0] * base['dt']) / 1000.0
    sv, sw, cnt = gp.measure_stream_stats(p1, p2, vr, base['poly_v'], base['poly_p2'], 30.0)
    bins_t = {}
    for b, (lo, hi, lbl) in enumerate([(-60.0, -40.0, 'bin0_-60_-40'), (-40.0, -20.0, 'bin1_-40_-20'), (-20.0, 0.0, 'bin2_-20_0')]):
        mb = (p1 >= lo) & (p1 < hi)
        if np.sum(mb) >= 5:
            q25, q50, q75 = np.percentile(t_strip_gyr[mb], [25, 50, 75])
            bins_t[lbl] = {
                't_strip_q25_50_75_gyr': [round(float(q25), 2), round(float(q50), 2), round(float(q75), 2)],
                'sv_unpert': round(float(sv[b]), 3),
                'sw_unpert': round(float(sw[b]), 3),
                'cnt_unpert': int(cnt[b]),
            }
        else:
            bins_t[lbl] = {'t_strip_q25_50_75_gyr': None, 'sv_unpert': None, 'sw_unpert': None, 'cnt_unpert': int(cnt[b])}
    return bins_t


def build_adjs_general(specs, lmc, N_arm=1500, dt=0.5, M_slices=81):
    adjs = {}
    t0 = time.time()
    for spec in specs:
        mode, age, Msat, ptag, td = spec
        prog_w0 = gp.GD1_PROG_P20 if ptag == 'p20' else gp.GD1_PROG_M21
        na = 2500 if (ptag == 'p20' and age <= 3.6 and Msat < 5e4 and td <= -1400.0) else N_arm
        st = gp.build_base_stream(age, Msat, mode, lmc, N_arm=na, dt=dt, t_dissolve_myr=td, seed=42, prog_w0=prog_w0)
        adjs[spec] = ae.build_adjoint_cache(st, lmc, M_slices=M_slices, dt=dt)
    print(f"  Built {len(specs)} base+adjoint caches in {time.time()-t0:.1f}s", flush=True)
    return adjs


def _run_batch_on_single_pool(adj, pool_arr, L_per_bin, lam_cdm, N_cdm_per, N_prior_per, seed_base, m_idx, norm_min=0.05):
    z_empty = np.zeros(adj['N_keep'], dtype=np.float64)
    sv0, _, cu0 = ae._measure_binned_nb(adj['phi1_0'], adj['dp2_0'], adj['dv_0'], z_empty, z_empty, z_empty, 30.0)
    sp_pool = np.zeros((1, 3, adj['N_keep']), dtype=np.float32)
    rng = np.random.default_rng(seed_base + m_idx * 97)
    out = {}
    for tag_idx, (tag, N_run) in enumerate([
        ('fixed_cdm',       N_cdm_per),
        ('model1',          N_prior_per),
        ('model1_cdm_shmf', N_prior_per),
        ('model2',          N_prior_per),
    ]):
        if norm_min == 0.05:
            pr = ae.sample_prior(tag, N_run, rng)
        else:
            if tag == 'model1':
                continue
            pr = rsc.sample_prior_flex(tag, N_run, rng, norm_min=norm_min)
        if tag == 'model1':
            continue
        lam_mat = ae.compute_lam_mat(lam_cdm, pr['norm'], pr['M_hm'])
        s_seed = int(seed_base + m_idx * 1009 + tag_idx * 10007) & 0x7FFFFFFF
        sv, sw, cnt = ae.simulate_batch_from_pool_nb(
            pool_arr, L_per_bin, lam_mat, pr['log_ar_8'],
            adj['phi1_0'], adj['dp2_0'], adj['dv_0'], sp_pool, 0, 30.0, s_seed
        )
        out[tag] = (sv, sw, cnt, np.repeat(cu0[None, :], N_run, axis=0), pr)
    return out, sv0


def _build_pool_with_times(adj_cache, seed=1001, **kw):
    """Exact same RNG draw sequence as adjoint_engine.build_encounter_pool, also returning t_imp_arr."""
    base = adj_cache['base']
    rng = np.random.default_rng(seed)
    lut = ae.get_tnfw_f2d_lut()
    profile = kw.get('profile', 'vlii_hern')
    sigma_ln_r = kw.get('sigma_ln_r', 0.0)
    disk_factor = kw.get('disk_factor', 1.0)
    gamma_evol = kw.get('gamma_evol', 0.0)
    lmc_boost = kw.get('lmc_boost', 1.0)
    b_max_fac = kw.get('b_max_fac', 5.0)
    L_per_bin = kw.get('L_per_bin', 450)

    rate_info = gp.subhalo_rate_and_cdf(
        base['prog_fwd'], base['t_age'], adj_cache['l_seg'],
        logM_min=5.0, logM_max=9.0, b_max_fac=b_max_fac,
        disk_factor=disk_factor, gamma_evol=gamma_evol,
        host_mode=base['mode'], lmc_boost=lmc_boost,
        M_hm=0.0, norm=1.0, n_mass=400, n_time=300
    )
    lam_cdm = np.zeros(8, dtype=np.float64)
    lm_g = rate_info['logM_grid']; rd_g = rate_info['rate_dlogM']
    for b in range(8):
        sub_lm = np.linspace(ae.MASS_BIN_EDGES[b], ae.MASS_BIN_EDGES[b + 1], 50)
        lam_cdm[b] = float(np.trapezoid(np.interp(sub_lm, lm_g, rd_g), sub_lm))

    t_slices = adj_cache['t_slices']; M_slices = len(t_slices)
    L_tot = 8 * L_per_bin
    sidx_arr = np.empty(L_tot, dtype=np.int64)
    t_imp_arr = np.empty(L_tot, dtype=np.float64)
    x0_arr = np.empty((L_tot, 3)); v0_arr = np.empty((L_tot, 3)); m_arr = np.empty(L_tot)
    NA = len(ae.AR_GRID); rs_mat = np.empty((L_tot, NA)); tau_mat = np.ones((L_tot, NA))
    prof_type = 1 if profile == 'ch26_tnfw' else 0
    p1_lo, p1_hi = adj_cache['phi1_imp_range']

    for b in range(8):
        sub_lm = np.linspace(ae.MASS_BIN_EDGES[b], ae.MASS_BIN_EDGES[b + 1], 64)
        sub_rd = np.interp(sub_lm, lm_g, rd_g)
        sub_cdf = np.cumsum(sub_rd); sub_cdf = (sub_cdf - sub_cdf[0]) / max(sub_cdf[-1] - sub_cdf[0], 1e-30)
        M_draw = 10.0 ** np.interp(rng.random(L_per_bin), sub_cdf, sub_lm)
        t_draw = np.interp(rng.random(L_per_bin), rate_info['cdf_t'], rate_info['ts'])
        sig_draw = np.interp(t_draw, rate_info['ts'], rate_info['sig_t_kms'])
        s_draw = np.clip(np.round((t_draw + base['t_age']) / base['t_age'] * (M_slices - 1)).astype(np.int64), 1, M_slices - 1)
        phi1_draw = rng.uniform(p1_lo, p1_hi, L_per_bin)
        b_draw = rng.uniform(0.0, 1.0, L_per_bin) * (b_max_fac * gp.rs_vlii(M_draw))
        ang_draw = rng.uniform(0.0, 2.0 * np.pi, L_per_bin)
        scat_draw = np.exp(np.clip(rng.normal(0.0, sigma_ln_r, L_per_bin), -3.0 * sigma_ln_r, 3.0 * sigma_ln_r)) if sigma_ln_r > 0 else np.ones(L_per_bin)
        for j in range(L_per_bin):
            idx = b * L_per_bin + j; s_i = int(s_draw[j])
            X_I, V_I = ae.sample_impact_on_slice(adj_cache, s_i, phi1_draw[j], b_draw[j], ang_draw[j], sig_draw[j], rng)
            if X_I is None:
                s_i = M_slices - 1
                X_I, V_I = ae.sample_impact_on_slice(adj_cache, s_i, phi1_draw[j], b_draw[j], ang_draw[j], sig_draw[j], rng)
            sidx_arr[idx] = s_i; t_imp_arr[idx] = t_slices[s_i]
            x0_arr[idx] = X_I; v0_arr[idx] = V_I; m_arr[idx] = M_draw[j]
            if profile == 'vlii_hern':
                rs_mat[idx, :] = (gp.rs_vlii(M_draw[j]) * scat_draw[j]) * ae.AR_GRID
            elif profile == 'ch26_hern':
                rs_mat[idx, :] = (gp.rs_hern_chandra26(M_draw[j]) * scat_draw[j]) * ae.AR_GRID
            else:
                r50_0 = gp.r50_chandra26(M_draw[j]) * scat_draw[j]
                for a in range(NA):
                    rs_mat[idx, a], tau_mat[idx, a] = ae.tnfw_rs_tau_fast(M_draw[j], r50_0 * ae.AR_GRID[a], mu=0.06)

    pool = ae._fill_pool_nb(sidx_arr, x0_arr, v0_arr, m_arr, rs_mat, tau_mat, prof_type, lut,
                            adj_cache['pos_s'], adj_cache['vel_s'], adj_cache['Jv_s'], adj_cache['act_s'])
    return {'pool': pool, 'L_per_bin': L_per_bin, 'lam_cdm': lam_cdm, 't_imp_arr': t_imp_arr}


def _pack_collector(col):
    def cat_pr(pl):
        return {k: np.concatenate([p[k] for p in pl], 0) for k in ['norm', 'M_hm', 'log_ar_dec']}
    return (
        np.vstack(col['sv_c']),  np.vstack(col['sw_c']),  np.vstack(col['cn_c']),  np.vstack(col['cu_c']),
        np.vstack(col['sv_1c']), np.vstack(col['sw_1c']), np.vstack(col['cn_1c']), np.vstack(col['cu_1c']), cat_pr(col['pr_1c']),
        np.vstack(col['sv_2']),  np.vstack(col['sw_2']),  np.vstack(col['cn_2']),  np.vstack(col['cu_2']),  cat_pr(col['pr_2']),
        float(np.mean(col['n_enc'])),
    )


def _new_col():
    return {k: [] for k in ['sv_c', 'sw_c', 'cn_c', 'cu_c', 'sv_1c', 'sw_1c', 'cn_1c', 'cu_1c', 'pr_1c',
                            'sv_2', 'sw_2', 'cn_2', 'cu_2', 'pr_2', 'n_enc']}


def _append_col(col, res_m, lam_cdm):
    col['n_enc'].append(float(np.sum(lam_cdm)))
    for tag, ks in [('fixed_cdm', ('sv_c', 'sw_c', 'cn_c', 'cu_c', None)),
                    ('model1_cdm_shmf', ('sv_1c', 'sw_1c', 'cn_1c', 'cu_1c', 'pr_1c')),
                    ('model2', ('sv_2', 'sw_2', 'cn_2', 'cu_2', 'pr_2'))]:
        sv, sw, cn, cu, pr = res_m[tag]
        col[ks[0]].append(sv); col[ks[1]].append(sw); col[ks[2]].append(cn); col[ks[3]].append(cu)
        if ks[4] is not None:
            col[ks[4]].append(pr)


def simulate_streaming(
    specs, adjs, pool_kw, N_cdm_per, N_prior_per, seed_base,
    norm_min=0.05, shrink_b=False, pool_seed0=1001, pool_seed_step=37,
    also_subset_specs=None, sub_N_cdm=8000, sub_N_pr=16000, sub_seed_base=45000,
    do_epoch_split_on=None, t_split_myr=-2000.0
):
    """
    Build ONE pool (650 MB) at a time for each spec in `specs`, simulate main cell
    (and optional subset cell and/or epoch-split early/late cells using the EXACT same pool!),
    then immediately free the pool to keep peak RAM < 1.8 GB!
    """
    col_main = _new_col()
    col_sub = _new_col() if also_subset_specs is not None else None
    ep_cols = {'early_lt_m2Gyr': _new_col(), 'late_ge_m2Gyr': _new_col()} if do_epoch_split_on is not None else None
    ep_unpert = []
    ep_frac_early = []

    sub_idx = 0
    for m_idx, spec in enumerate(specs):
        adj = adjs[spec]
        if shrink_b:
            pd = rsc.build_pool_flexible(adj, shrink_b=True, use_raw_jac=False, L_per_bin=350, seed=pool_seed0 + m_idx * pool_seed_step)
        else:
            pd = _build_pool_with_times(adj, seed=pool_seed0 + m_idx * pool_seed_step, **pool_kw)

        res_m, sv0 = _run_batch_on_single_pool(adj, pd['pool'], pd['L_per_bin'], pd['lam_cdm'],
                                               N_cdm_per, N_prior_per, seed_base, m_idx, norm_min=norm_min)
        _append_col(col_main, res_m, pd['lam_cdm'])

        if also_subset_specs is not None and spec in also_subset_specs:
            res_s, _ = _run_batch_on_single_pool(adj, pd['pool'], pd['L_per_bin'], pd['lam_cdm'],
                                                 sub_N_cdm, sub_N_pr, sub_seed_base, sub_idx, norm_min=0.05)
            _append_col(col_sub, res_s, pd['lam_cdm'])
            if do_epoch_split_on == 'subset':
                ep_unpert.append(sv0)
                is_early = pd['t_imp_arr'] < t_split_myr
                ep_frac_early.append(float(np.mean(is_early)))
                p_e = pd['pool'].copy(); p_e[~is_early] = 0.0
                res_e, _ = _run_batch_on_single_pool(adj, p_e, pd['L_per_bin'], pd['lam_cdm'],
                                                     sub_N_cdm, sub_N_pr, sub_seed_base, sub_idx, norm_min=0.05)
                _append_col(ep_cols['early_lt_m2Gyr'], res_e, pd['lam_cdm'])
                del p_e
                p_l = pd['pool'].copy(); p_l[is_early] = 0.0
                res_l, _ = _run_batch_on_single_pool(adj, p_l, pd['L_per_bin'], pd['lam_cdm'],
                                                     sub_N_cdm, sub_N_pr, sub_seed_base, sub_idx, norm_min=0.05)
                _append_col(ep_cols['late_ge_m2Gyr'], res_l, pd['lam_cdm'])
                del p_l
            sub_idx += 1
        elif do_epoch_split_on == 'main':
            ep_unpert.append(sv0)
            is_early = pd['t_imp_arr'] < t_split_myr
            ep_frac_early.append(float(np.mean(is_early)))
            p_e = pd['pool'].copy(); p_e[~is_early] = 0.0
            res_e, _ = _run_batch_on_single_pool(adj, p_e, pd['L_per_bin'], pd['lam_cdm'],
                                                 N_cdm_per, N_prior_per, seed_base, m_idx, norm_min=0.05)
            _append_col(ep_cols['early_lt_m2Gyr'], res_e, pd['lam_cdm'])
            del p_e
            p_l = pd['pool'].copy(); p_l[is_early] = 0.0
            res_l, _ = _run_batch_on_single_pool(adj, p_l, pd['L_per_bin'], pd['lam_cdm'],
                                                 N_cdm_per, N_prior_per, seed_base, m_idx, norm_min=0.05)
            _append_col(ep_cols['late_ge_m2Gyr'], res_l, pd['lam_cdm'])
            del p_l

        del pd; gc.collect()

    out_main = _pack_collector(col_main)
    out_sub = _pack_collector(col_sub) if col_sub is not None else None
    out_ep = None
    if ep_cols is not None:
        out_ep = {
            'unpert_sv': np.array(ep_unpert),
            'frac_early': float(np.mean(ep_frac_early)),
            'full_all_t': out_sub if do_epoch_split_on == 'subset' else out_main,
            'early_lt_m2Gyr': _pack_collector(ep_cols['early_lt_m2Gyr']),
            'late_ge_m2Gyr': _pack_collector(ep_cols['late_ge_m2Gyr']),
        }
    return out_main, out_sub, out_ep


def evaluate_suite_on_sim(
    cell_name, sim_tuple, obs_grid, variants, ref_profile,
    tail_keys, unperm_keys, literal_cnt=False,
    do_finite_abc=False, cf_pdfs=None
):
    sv_c, sw_c, cn_c, cu_c, sv_1c, sw_1c, cn_1c, cu_1c, pr_1c, sv_2, sw_2, cn_2, cu_2, pr_2, mean_N = sim_tuple
    cell_out = {
        'ref_profile': ref_profile,
        'mean_N_enc_cdm': round(mean_N, 2),
        'cdm_per_bin': summarize_per_bin_cdm(sv_c, sw_c),
        'permuted_tail_ladder': {},
        'unpermuted_bin_order': {},
    }
    for k in tail_keys:
        cell_out['permuted_tail_ladder'][k] = eval_single_dataset(
            sv_c, sw_c, cn_c, cu_c, sv_1c, sw_1c, cn_1c, cu_1c, pr_1c, sv_2, sw_2, cn_2, cu_2, pr_2,
            obs_grid, variants[k], ref_profile, permute_bins=True, literal_cnt=literal_cnt
        )
    for k in unperm_keys:
        cell_out['unpermuted_bin_order'][k] = eval_single_dataset(
            sv_c, sw_c, cn_c, cu_c, sv_1c, sw_1c, cn_1c, cu_1c, pr_1c, sv_2, sw_2, cn_2, cu_2, pr_2,
            obs_grid, variants[k], ref_profile, permute_bins=False, literal_cnt=literal_cnt
        )
    if do_finite_abc:
        cell_out['exact_finite_eps_abc'] = {}
        for ak in ['D0_fig10', 'D0_f10_g1e-3', 'D0_f10_gcont', 'D0_f10_skewnorm', 'D0_f10_weibull']:
            cell_out['exact_finite_eps_abc'][ak] = eval_exact_finite_eps_abc(
                sv_c, sw_c, cn_c, cu_c, sv_1c, sw_1c, cn_1c, cu_1c, pr_1c, sv_2, sw_2, cn_2, cu_2, pr_2,
                obs_grid, variants[ak], ref_profile, eps_list=(0.30, 0.50), permute_bins=True
            )
    if cf_pdfs is not None:
        cell_out['point1_counterfactuals'] = {}
        for ck, cpdf in cf_pdfs.items():
            cell_out['point1_counterfactuals'][ck] = eval_single_dataset(
                sv_c, sw_c, cn_c, cu_c, sv_1c, sw_1c, cn_1c, cu_1c, pr_1c, sv_2, sw_2, cn_2, cu_2, pr_2,
                obs_grid, cpdf, ref_profile, permute_bins=True, literal_cnt=literal_cnt
            )

    p0 = cell_out['permuted_tail_ladder']['D0_fig10']
    pg1 = cell_out['permuted_tail_ladder']['D0_f10_g1e-3']
    pgc = cell_out['permuted_tail_ladder']['D0_f10_gcont']
    u0 = cell_out['unpermuted_bin_order']['D0_fig10']
    print(f"  [{cell_name:24s}] PERM D0_f10: BF={p0['BF']:5.2f} M2={p0['M2_68LL']} | "
          f"g1e-3: BF={pg1['BF']:5.2f} M2={pg1['M2_68LL']} | "
          f"gcont: BF={pgc['BF']:5.2f} M2={pgc['M2_68LL']} | "
          f"UNPERM D0_f10: BF={u0['BF']:5.2f} M2={u0['M2_68LL']}", flush=True)
    return cell_out


def summarize_epoch_split(grp_name, ep_pkg, obs_grid, variants, N_cdm_per):
    unpert_sv = ep_pkg['unpert_sv']
    n_mod = unpert_sv.shape[0]
    out = {
        'unpert_sv_per_model': np.round(unpert_sv, 3).tolist(),
        'unpert_rms_sv_per_bin': [round(float(np.sqrt(np.mean(unpert_sv[:, b] ** 2))), 3) for b in range(3)],
        'frac_encounters_early_lt_m2Gyr': round(ep_pkg['frac_early'], 4),
        'epochs': {},
    }
    for ep_name in ['full_all_t', 'early_lt_m2Gyr', 'late_ge_m2Gyr']:
        sv_c, sw_c, cn_c, cu_c, sv_1c, sw_1c, cn_1c, cu_1c, pr_1c, sv_2, sw_2, cn_2, cu_2, pr_2, _ = ep_pkg[ep_name]
        ex_rms = []
        for b in range(3):
            ex_vars = []
            for mi in range(n_mod):
                sub = sv_c[mi * N_cdm_per:(mi + 1) * N_cdm_per, b]
                sub = sub[sub >= 0]
                ex_vars.append(max(float(np.mean(sub * sub) - unpert_sv[mi, b] ** 2), 0.0))
            ex_rms.append(round(float(np.sqrt(np.mean(ex_vars))), 3))
        ep_out = {
            'cdm_per_bin': summarize_per_bin_cdm(sv_c, sw_c),
            'excess_subhalo_rms_kms_per_bin': ex_rms,
        }
        for pm_lbl, pm in [('PERM', True), ('UNPERM', False)]:
            ep_out[pm_lbl] = {}
            for dk in ['D0_fig10', 'D0_f10_gcont']:
                ep_out[pm_lbl][dk] = eval_single_dataset(
                    sv_c, sw_c, cn_c, cu_c, sv_1c, sw_1c, cn_1c, cu_1c, pr_1c, sv_2, sw_2, cn_2, cu_2, pr_2,
                    obs_grid, variants[dk], 'ch26_tnfw', permute_bins=pm
                )
        out['epochs'][ep_name] = ep_out
        print(f"  [EPOCH {grp_name} {ep_name:14s}] unpert={out['unpert_rms_sv_per_bin']} ex_sub={ex_rms} | "
              f"UNPERM D0={ep_out['UNPERM']['D0_fig10']['BF']:.2f} ({ep_out['UNPERM']['D0_fig10']['M2_68LL']}) "
              f"gc={ep_out['UNPERM']['D0_f10_gcont']['BF']:.2f} | PERM D0={ep_out['PERM']['D0_fig10']['BF']:.2f}", flush=True)
    return out


def main():
    t_start = time.time()
    assert gp.run_profile_unit_tests()
    lmc = gp.load_lmc_tracks(os.path.join(DATA_DIR, 'lmc_mw_tracks.npz'))
    obs_npz = np.load(os.path.join(DATA_DIR, 'obs_posteriors.npz'))
    obs_grid = obs_npz['sgrid']
    obs_dict = {k: obs_npz[k] for k in obs_npz.files if k != 'sgrid'}

    variants, variant_meta = build_tail_variants(obs_grid, obs_dict)
    cf_pdfs, cf_meta = build_point1_counterfactuals(obs_grid, obs_dict)

    tail_keys = [
        'D0_fig10', 'D0_f10_g1e-4', 'D0_f10_g5e-4', 'D0_f10_g1e-3', 'D0_f10_g2p5e-3',
        'D0_f10_gcont', 'D0_f10_e1e-3', 'D0_f10_econt', 'D0_f10_u1e-3',
        'D0_f10_skewnorm', 'D0_f10_weibull',
        'D0_nib26', 'D1_ap', 'D2_pm1',
    ]
    unperm_keys = ['D0_fig10', 'D0_f10_g1e-3', 'D0_f10_gcont', 'D0_nib26', 'D1_ap', 'D2_pm1']

    print("=== Review Round 2 Unified Diagnostics (Points 1, 2, & 3; Low-Memory Streaming) ===", flush=True)
    results = {
        'tail_variants_meta': variant_meta,
        'point1_cf_meta': cf_meta,
        'production_cells': {},
        'controlled_2x2_dissolution_binorder': {},
        'epoch_split_decomposition': {},
        'stripping_diagnostics': {},
    }

    vlii_kw = dict(profile='vlii_hern', sigma_ln_r=0.0, disk_factor=1.0, gamma_evol=0.0, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    j1b_kw  = dict(profile='ch26_tnfw', sigma_ln_r=0.4, disk_factor=0.70, gamma_evol=0.259, lmc_boost=1.3, b_max_fac=5.0, L_per_bin=450)
    j2_kw   = dict(profile='ch26_tnfw', sigma_ln_r=0.4, disk_factor=0.70, gamma_evol=0.15,  lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)

    # =========================================================================
    # BLOCK A: STATIC HOST H0
    # =========================================================================
    print("\n--- BLOCK A: Static Host H0 ---", flush=True)
    specs_H0_p20_prod     = [(0, a, m, 'p20', -1500.0 if (a <= 3.6 and m < 5e4) else -500.0) for a in [3.5, 5.0, 8.0] for m in [2e4, 1e5]]
    specs_H0_p20_58_td500 = [s for s in specs_H0_p20_prod if s[1] in (5.0, 8.0)]
    specs_H0_p20_58_td200 = [(0, a, m, 'p20', -200.0) for a in [5.0, 8.0] for m in [2e4, 1e5]]
    specs_H0_m21_prod     = [(0, a, m, 'm21', -200.0) for a in [3.5, 5.0, 8.0] for m in [2e4, 1e5]]
    specs_H0_m21_58_td200 = [s for s in specs_H0_m21_prod if s[1] in (5.0, 8.0)]
    specs_H0_m21_58_td500 = [(0, a, m, 'm21', -500.0) for a in [5.0, 8.0] for m in [2e4, 1e5]]

    adjs_H0_p20 = build_adjs_general(specs_H0_p20_prod + specs_H0_p20_58_td200, lmc)
    for sp in specs_H0_p20_58_td500 + specs_H0_p20_58_td200:
        results['stripping_diagnostics'][f"H{sp[0]}_a{sp[1]:.0f}_M{sp[2]:.0e}_{sp[3]}_td{int(-sp[4])}"] = stream_stripping_diagnostics(adjs_H0_p20[sp]['base'])

    sim_A0, sim_c0, _ = simulate_streaming(
        specs_H0_p20_prod, adjs_H0_p20, vlii_kw, 8000, 18000, 11000,
        also_subset_specs=specs_H0_p20_58_td500, sub_N_cdm=8000, sub_N_pr=18000, sub_seed_base=41000
    )
    results['production_cells']['A0_baseline'] = evaluate_suite_on_sim(
        'A0_baseline', sim_A0, obs_grid, variants, 'vlii_hern', tail_keys, unperm_keys, do_finite_abc=True
    )
    results['controlled_2x2_dissolution_binorder']['CTRL_H0_p20_td500'] = evaluate_suite_on_sim(
        'CTRL_H0_p20_td500', sim_c0, obs_grid, variants, 'vlii_hern', unperm_keys, unperm_keys
    )
    del sim_A0, sim_c0; gc.collect()

    sim_C2, _, _ = simulate_streaming(
        specs_H0_p20_prod, adjs_H0_p20, vlii_kw, 6000, 15000, 50000,
        norm_min=1e-3, shrink_b=True, pool_seed0=100, pool_seed_step=1
    )
    results['production_cells']['C2_p20_fig10_shrk'] = evaluate_suite_on_sim(
        'C2_p20_fig10_shrk', sim_C2, obs_grid, variants, 'vlii_hern', tail_keys, unperm_keys, literal_cnt=True
    )
    del sim_C2; gc.collect()

    sim_c, _, _ = simulate_streaming(specs_H0_p20_58_td200, adjs_H0_p20, vlii_kw, 8000, 18000, 42000)
    results['controlled_2x2_dissolution_binorder']['CTRL_H0_p20_td200'] = evaluate_suite_on_sim(
        'CTRL_H0_p20_td200', sim_c, obs_grid, variants, 'vlii_hern', unperm_keys, unperm_keys
    )
    del sim_c, adjs_H0_p20; gc.collect()

    adjs_H0_m21 = build_adjs_general(specs_H0_m21_prod + specs_H0_m21_58_td500, lmc)
    for sp in specs_H0_m21_58_td200 + specs_H0_m21_58_td500:
        results['stripping_diagnostics'][f"H{sp[0]}_a{sp[1]:.0f}_M{sp[2]:.0e}_{sp[3]}_td{int(-sp[4])}"] = stream_stripping_diagnostics(adjs_H0_m21[sp]['base'])

    sim_M0, sim_cm, _ = simulate_streaming(
        specs_H0_m21_prod, adjs_H0_m21, vlii_kw, 8000, 20000, 31000,
        also_subset_specs=specs_H0_m21_58_td200, sub_N_cdm=8000, sub_N_pr=18000, sub_seed_base=43000
    )
    results['production_cells']['M0_m21_baseline'] = evaluate_suite_on_sim(
        'M0_m21_baseline', sim_M0, obs_grid, variants, 'vlii_hern', tail_keys, unperm_keys,
        do_finite_abc=True, cf_pdfs=cf_pdfs
    )
    results['controlled_2x2_dissolution_binorder']['CTRL_H0_m21_td200'] = evaluate_suite_on_sim(
        'CTRL_H0_m21_td200', sim_cm, obs_grid, variants, 'vlii_hern', unperm_keys, unperm_keys
    )
    del sim_M0, sim_cm; gc.collect()

    sim_c, _, _ = simulate_streaming(specs_H0_m21_58_td500, adjs_H0_m21, vlii_kw, 8000, 18000, 44000)
    results['controlled_2x2_dissolution_binorder']['CTRL_H0_m21_td500'] = evaluate_suite_on_sim(
        'CTRL_H0_m21_td500', sim_c, obs_grid, variants, 'vlii_hern', unperm_keys, unperm_keys
    )
    del sim_c, adjs_H0_m21; gc.collect()

    # =========================================================================
    # BLOCK B: GROWING MW + LMC HOST H1
    # =========================================================================
    print("\n--- BLOCK B: Growing MW+LMC Host H1 ---", flush=True)
    specs_H1_p20_nib     = [(1, a, m, 'p20', -1500.0 if (a <= 3.6 and m < 5e4) else -500.0) for a in [3.5, 5.0, 8.0] for m in [2e4, 1e5]]
    specs_H1_p20_10      = specs_H1_p20_nib + [(1, 10.0, m, 'p20', -500.0) for m in [2e4, 1e5]]
    specs_H1_p20_58_td500 = [s for s in specs_H1_p20_nib if s[1] in (5.0, 8.0)]
    specs_H1_p20_58_td200 = [(1, a, m, 'p20', -200.0) for a in [5.0, 8.0] for m in [2e4, 1e5]]

    adjs_H1_p20 = build_adjs_general(specs_H1_p20_10 + specs_H1_p20_58_td200, lmc)
    for sp in specs_H1_p20_58_td500 + specs_H1_p20_58_td200:
        results['stripping_diagnostics'][f"H{sp[0]}_a{sp[1]:.0f}_M{sp[2]:.0e}_{sp[3]}_td{int(-sp[4])}"] = stream_stripping_diagnostics(adjs_H1_p20[sp]['base'])

    sim_J1b, sim_c, ep_p20 = simulate_streaming(
        specs_H1_p20_nib, adjs_H1_p20, j1b_kw, 8000, 15000, 23500,
        also_subset_specs=specs_H1_p20_58_td500, sub_N_cdm=8000, sub_N_pr=16000, sub_seed_base=45000,
        do_epoch_split_on='subset', t_split_myr=-2000.0
    )
    results['production_cells']['J1b_joint_ages3p5_8'] = evaluate_suite_on_sim(
        'J1b_joint_ages3p5_8', sim_J1b, obs_grid, variants, 'ch26_tnfw', tail_keys, unperm_keys, do_finite_abc=True
    )
    results['controlled_2x2_dissolution_binorder']['CTRL_H1_p20_td500'] = evaluate_suite_on_sim(
        'CTRL_H1_p20_td500', sim_c, obs_grid, variants, 'ch26_tnfw', unperm_keys, unperm_keys
    )
    results['epoch_split_decomposition']['CTRL_H1_p20_td500'] = summarize_epoch_split(
        'CTRL_H1_p20_td500', ep_p20, obs_grid, variants, 8000
    )
    del sim_J1b, sim_c, ep_p20; gc.collect()

    sim_c, _, _ = simulate_streaming(specs_H1_p20_58_td200, adjs_H1_p20, j1b_kw, 8000, 16000, 46000)
    results['controlled_2x2_dissolution_binorder']['CTRL_H1_p20_td200'] = evaluate_suite_on_sim(
        'CTRL_H1_p20_td200', sim_c, obs_grid, variants, 'ch26_tnfw', unperm_keys, unperm_keys
    )
    del sim_c; gc.collect()

    sim_J2, _, _ = simulate_streaming(specs_H1_p20_10, adjs_H1_p20, j2_kw, 6000, 12000, 26000)
    results['production_cells']['J2_joint_conservative'] = evaluate_suite_on_sim(
        'J2_joint_conservative', sim_J2, obs_grid, variants, 'ch26_tnfw', tail_keys, unperm_keys
    )
    del sim_J2, adjs_H1_p20; gc.collect()

    specs_H1_m21_nib     = [(1, a, m, 'm21', -200.0) for a in [3.5, 5.0, 8.0] for m in [2e4, 1e5]]
    specs_H1_m21_10      = specs_H1_m21_nib + [(1, 10.0, m, 'm21', -200.0) for m in [2e4, 1e5]]
    specs_H1_m21_58_td200 = [s for s in specs_H1_m21_nib if s[1] in (5.0, 8.0)]
    specs_H1_m21_58_td500 = [(1, a, m, 'm21', -500.0) for a in [5.0, 8.0] for m in [2e4, 1e5]]

    adjs_H1_m21 = build_adjs_general(specs_H1_m21_10 + specs_H1_m21_58_td500, lmc)
    for sp in specs_H1_m21_58_td200 + specs_H1_m21_58_td500:
        results['stripping_diagnostics'][f"H{sp[0]}_a{sp[1]:.0f}_M{sp[2]:.0e}_{sp[3]}_td{int(-sp[4])}"] = stream_stripping_diagnostics(adjs_H1_m21[sp]['base'])

    sim_M2, sim_cm, _ = simulate_streaming(
        specs_H1_m21_nib, adjs_H1_m21, j1b_kw, 8000, 16000, 33000,
        also_subset_specs=specs_H1_m21_58_td200, sub_N_cdm=8000, sub_N_pr=16000, sub_seed_base=47000
    )
    results['production_cells']['M2_m21_J1b_ages3p5_8'] = evaluate_suite_on_sim(
        'M2_m21_J1b_ages3p5_8', sim_M2, obs_grid, variants, 'ch26_tnfw', tail_keys, unperm_keys,
        do_finite_abc=True, cf_pdfs=cf_pdfs
    )
    results['controlled_2x2_dissolution_binorder']['CTRL_H1_m21_td200'] = evaluate_suite_on_sim(
        'CTRL_H1_m21_td200', sim_cm, obs_grid, variants, 'ch26_tnfw', unperm_keys, unperm_keys
    )
    del sim_M2, sim_cm; gc.collect()

    sim_c, _, ep_m21 = simulate_streaming(
        specs_H1_m21_58_td500, adjs_H1_m21, j1b_kw, 8000, 16000, 48000,
        do_epoch_split_on='main', t_split_myr=-2000.0
    )
    results['controlled_2x2_dissolution_binorder']['CTRL_H1_m21_td500'] = evaluate_suite_on_sim(
        'CTRL_H1_m21_td500', sim_c, obs_grid, variants, 'ch26_tnfw', unperm_keys, unperm_keys
    )
    results['epoch_split_decomposition']['CTRL_H1_m21_td500'] = summarize_epoch_split(
        'CTRL_H1_m21_td500', ep_m21, obs_grid, variants, 8000
    )
    del sim_c, ep_m21; gc.collect()

    sim_M3, _, _ = simulate_streaming(specs_H1_m21_10, adjs_H1_m21, j2_kw, 6000, 14000, 34000)
    results['production_cells']['M3_m21_J2_conservative'] = evaluate_suite_on_sim(
        'M3_m21_J2_conservative', sim_M3, obs_grid, variants, 'ch26_tnfw', tail_keys, unperm_keys, cf_pdfs=cf_pdfs
    )
    del sim_M3, adjs_H1_m21; gc.collect()

    # =========================================================================
    # BLOCK C: TRIAXIAL EVOLVED CDM H2 (J3, M4)
    # =========================================================================
    print("\n--- BLOCK C: Triaxial Growing MW+LMC Host H2 ---", flush=True)
    specs_H2_p20 = [(2, a, m, 'p20', -500.0) for a in [5.0, 8.0, 10.0] for m in [2e4, 1e5]]
    adjs_H2_p20 = build_adjs_general(specs_H2_p20, lmc)
    sim_J3, _, _ = simulate_streaming(specs_H2_p20, adjs_H2_p20, j1b_kw, 6000, 12000, 28000)
    results['production_cells']['J3_joint_triax'] = evaluate_suite_on_sim(
        'J3_joint_triax', sim_J3, obs_grid, variants, 'ch26_tnfw', tail_keys, unperm_keys
    )
    del sim_J3, adjs_H2_p20; gc.collect()

    specs_H2_m21 = [(2, a, m, 'm21', -200.0) for a in [5.0, 8.0, 10.0] for m in [2e4, 1e5]]
    adjs_H2_m21 = build_adjs_general(specs_H2_m21, lmc)
    sim_M4, _, _ = simulate_streaming(specs_H2_m21, adjs_H2_m21, j1b_kw, 6000, 14000, 35000)
    results['production_cells']['M4_m21_J3_triax'] = evaluate_suite_on_sim(
        'M4_m21_J3_triax', sim_M4, obs_grid, variants, 'ch26_tnfw', tail_keys, unperm_keys, cf_pdfs=cf_pdfs
    )
    del sim_M4, adjs_H2_m21; gc.collect()

    results['total_elapsed_s'] = round(time.time() - t_start, 1)
    with open(OUT_JSON, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\n=== ALL UNIFIED REVIEW DIAGNOSTICS COMPLETED in {results['total_elapsed_s']:.1f}s -> {OUT_JSON} ===", flush=True)


if __name__ == '__main__':
    main()
