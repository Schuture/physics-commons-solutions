"""
run_supplemental_checks.py — Fast (<1 min) deterministic supplemental checks
directly corroborating Points 1, 2, and 3 of the post-review revision:

  (1) Hierarchical binary-deconvolution fit to the 15 digitized bars of
      Nibauer et al. (2026) Fig. 10 Bin 1 (`D0_fig10`), uniting Point 1
      (`D0_fig10` vs. DESI DR2 `D1_ap`) and Point 2 (physically implied smooth
      left-tail mass P(sigma < 1.604 km/s) below the digitized histogram edge).
  (2) Direct full simultaneous 6D nonlinear multi-subhalo verification of the
      matched-dissolution-time `m21` control cell `CTRL_H1_m21_td500`
      (8 Gyr, 2e4 M_sun, H1 growing MW+LMC, Ch26 TNFW + scatter, t_diss = -500 Myr),
      directly anchoring both sides of the Point 3 matched-t_diss comparison in
      exact 6D nonlinear dynamics alongside `H1_Evolved_TNFW_8Gyr` (`p20`, td500).

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    PYTHONDONTWRITEBYTECODE=1 python3 run_supplemental_checks.py
"""
import os
import sys
import json
import time
import numpy as np
from scipy.optimize import minimize

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import prepare_desi_data as pdd
import gd1_physics as gp
import adjoint_engine as ae

DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
OUT_JSON = os.path.join(DATA_DIR, 'supplemental_checks.json')


def run_hierarchical_bin1_fit():
    """Fit exact hierarchical binary-deconvolution posterior to Fig. 10 Bin 1 bars."""
    edges, heights = pdd.FIG10_HIST[1]
    sgrid = pdd.SGRID
    bgrid = np.linspace(0.0, 9.0, 900)

    def model_bin1(s_obs, nu, mu_b, slo_b, shi_b):
        pb = pdd.split_normal_pdf(bgrid, mu_b, slo_b, shi_b)
        stot_mat = np.sqrt(sgrid[:, None] ** 2 + bgrid[None, :] ** 2)
        s_safe = np.maximum(stot_mat, 1e-4)
        lp = -nu * np.log(s_safe) - 0.5 * nu * (s_obs / s_safe) ** 2
        lp -= np.max(lp)
        l_mat = np.exp(lp)
        p_int = np.trapezoid(l_mat * pb[None, :], bgrid, axis=1)
        return p_int / max(np.trapezoid(p_int, sgrid), 1e-30)

    def bin_averages(p, renorm_trunc):
        if renorm_trunc:
            m_hi = (sgrid >= edges[0]) & (sgrid <= edges[-1])
            p_use = p / max(np.trapezoid(p[m_hi], sgrid[m_hi]), 1e-30)
        else:
            p_use = p
        avg = np.empty(len(heights))
        for j in range(len(heights)):
            m = (sgrid >= edges[j]) & (sgrid < edges[j + 1])
            avg[j] = np.trapezoid(p_use[m], sgrid[m]) / (edges[j + 1] - edges[j])
        return avg

    out = {}
    priors = [
        ('nib26_split_normal_2p6_p1p2_m1p4', (2.6, 1.4, 1.2)),
        ('sym_gauss_2p6_pm0p9',              (2.6, 0.9, 0.9)),
        ('sym_gauss_2p6_pm0p5',              (2.6, 0.5, 0.5)),
    ]
    for name, (mu_b, slo_b, shi_b) in priors:
        def loss(params):
            s_obs, log_nu = params
            if s_obs < 3.0 or s_obs > 8.0 or log_nu < np.log(8.0) or log_nu > np.log(300.0):
                return 1e9
            p = model_bin1(s_obs, np.exp(log_nu), mu_b, slo_b, shi_b)
            return float(np.mean((bin_averages(p, renorm_trunc=True) - heights) ** 2))

        res = minimize(loss, [5.5, np.log(50.0)], method='Nelder-Mead')
        s_best, nu_best = float(res.x[0]), float(np.exp(res.x[1]))
        p = model_bin1(s_best, nu_best, mu_b, slo_b, shi_b)
        rms_trunc = float(np.sqrt(np.mean((bin_averages(p, renorm_trunc=True) - heights) ** 2)))
        rms_raw = float(np.sqrt(np.mean((bin_averages(p, renorm_trunc=False) - heights) ** 2)))
        delta = float(np.trapezoid(p[sgrid < 1.604], sgrid[sgrid < 1.604]))
        p_tr = np.where((sgrid >= edges[0]) & (sgrid <= edges[-1]), p, 0.0)
        p_tr /= max(np.trapezoid(p_tr, sgrid), 1e-30)
        out[name] = {
            'binary_prior': {'mu': mu_b, 'sig_lo': slo_b, 'sig_hi': shi_b},
            's_obs_kms': round(s_best, 3),
            'nu_eff': round(nu_best, 1),
            'bin15_rms_trunc_renorm': round(rms_trunc, 5),
            'bin15_rms_untrunc': round(rms_raw, 5),
            'P_lt_1p604': round(delta, 5),
            'p_at_1p604': round(float(np.interp(1.604, sgrid, p)), 5),
            'full_summary': pdd.posterior_summary(sgrid, p),
            'trunc_1p604_7p288_summary': pdd.posterior_summary(sgrid, p_tr),
        }
    return out


def run_nl_6d_m21_td500():
    """Exact simultaneous 6D nonlinear verification of CTRL_H1_m21_td500 (8 Gyr, 2e4 M_sun, H1)."""
    t0 = time.time()
    lmc = gp.load_lmc_tracks(os.path.join(DATA_DIR, 'lmc_mw_tracks.npz'))
    lut = ae.get_tnfw_f2d_lut()
    st = gp.build_base_stream(
        8.0, 2e4, 1, lmc, N_arm=1200, dt=0.5,
        t_dissolve_myr=-500.0, seed=42, prog_w0=gp.GD1_PROG_M21
    )
    adj = ae.build_adjoint_cache(st, lmc, M_slices=81, dt=0.5)
    m0 = st['primary_mask']
    sv0, sw0, cnt0 = gp.measure_stream_stats(
        st['phi1'][m0], st['phi2'][m0], st['vgsr'][m0], st['poly_v'], st['poly_p2'], 30.0
    )
    rate_info = gp.subhalo_rate_and_cdf(
        st['prog_fwd'], st['t_age'], adj['l_seg'],
        logM_min=5.0, logM_max=9.0, b_max_fac=5.0,
        disk_factor=0.7, gamma_evol=0.259, host_mode=1,
        lmc_boost=1.3, M_hm=0.0, norm=1.0
    )
    n_trials = 12
    rng = np.random.default_rng(7000 + 14 * 97)
    sv_nl_all = np.empty((n_trials, 3))
    sv_ad_all = np.empty((n_trials, 3))
    sw_nl_all = np.empty((n_trials, 3))
    sw_ad_all = np.empty((n_trials, 3))
    t_slices = adj['t_slices']
    M_slices = len(t_slices)
    idx_keep = adj['idx_keep']
    init_xv_k = np.ascontiguousarray(st['init_xv'][idx_keep])
    strip_step_k = np.ascontiguousarray(st['strip_step'][idx_keep])
    K_list = []

    for tr in range(n_trials):
        K = int(rng.poisson(rate_info['N_tot']))
        K_list.append(K)
        sidx_a = np.empty(K, dtype=np.int64)
        t0_a = np.empty(K, dtype=np.float64)
        x0_a = np.empty((K, 3), dtype=np.float64)
        v0_a = np.empty((K, 3), dtype=np.float64)
        m_a = np.empty(K, dtype=np.float64)
        rs_a = np.empty(K, dtype=np.float64)
        tau_a = np.ones(K, dtype=np.float64)
        pr_a = np.ones(K, dtype=np.int64)
        for k in range(K):
            lm = float(np.interp(rng.random(), rate_info['cdf_M'], rate_info['logM_grid']))
            M_k = 10.0 ** lm
            t_d = float(np.interp(rng.random(), rate_info['cdf_t'], rate_info['ts']))
            sig_d = float(np.interp(t_d, rate_info['ts'], rate_info['sig_t_kms']))
            s_i = int(np.clip(round((t_d + st['t_age']) / st['t_age'] * (M_slices - 1)), 1, M_slices - 1))
            p1_d = float(rng.uniform(-75.0, 15.0))
            b_d = float(rng.uniform(0.0, 5.0 * gp.rs_vlii(M_k)))
            ang_d = float(rng.uniform(0.0, 2.0 * np.pi))
            X_I, V_I = ae.sample_impact_on_slice(adj, s_i, p1_d, b_d, ang_d, sig_d, rng)
            if X_I is None:
                s_i = M_slices - 1
                X_I, V_I = ae.sample_impact_on_slice(adj, s_i, p1_d, b_d, ang_d, sig_d, rng)
            sidx_a[k] = s_i
            t0_a[k] = t_slices[s_i]
            x0_a[k] = X_I
            v0_a[k] = V_I
            m_a[k] = M_k
            sc = float(np.exp(np.clip(rng.normal(0.0, 0.4), -1.2, 1.2)))
            r50 = sc * gp.r50_chandra26(M_k)
            rs_k, tau_k = ae.tnfw_rs_tau_fast(M_k, r50, mu=0.06)
            rs_a[k] = rs_k
            tau_a[k] = tau_k
            pr_a[k] = 1

        sv_ad, sw_ad, _ = ae.eval_realization_direct_nb(
            sidx_a, x0_a, v0_a, m_a, rs_a, tau_a, pr_a, lut,
            adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
            adj['pos_s'], adj['vel_s'], adj['Jv_s'], adj['act_s'], 30.0
        )
        nl_xv = gp.integrate_stream_multi_subhalo_nb(
            st['prog_fwd'], -st['t_age'], st['nsteps'], st['dt'], strip_step_k, init_xv_k,
            st['Msat'], 0.005, st['t_diss_step'],
            st['mode'], lmc['t_lmc'], lmc['traj_lmc'], lmc['a_mw'], st['m_lmc'], st['rs_lmc'],
            x0_a, v0_a, t0_a, m_a, rs_a, tau_a, pr_a, 150.0
        )
        p1_n, p2_n, _, vr_n = gp.sim_to_gd1_obs(nl_xv)
        sv_nl, sw_nl, _ = gp.measure_stream_stats(p1_n, p2_n, vr_n, st['poly_v'], st['poly_p2'], 30.0)
        sv_nl_all[tr] = sv_nl
        sw_nl_all[tr] = sw_nl
        sv_ad_all[tr] = sv_ad
        sw_ad_all[tr] = sw_ad

    ok = np.all(np.isfinite(sv_nl_all), axis=1) & np.all(np.isfinite(sv_ad_all), axis=1)
    diff_sv = np.abs(sv_nl_all[ok] - sv_ad_all[ok])
    bias_sv = sv_ad_all[ok] - sv_nl_all[ok]
    diff_sw = np.abs(sw_nl_all[ok] - sw_ad_all[ok])
    max_nl = np.max(sv_nl_all[ok], axis=1)
    max_ad = np.max(sv_ad_all[ok], axis=1)
    mid_nl = sv_nl_all[ok, 1]
    mid_ad = sv_ad_all[ok, 1]

    return {
        'regime': 'CTRL_H1_m21_td500_8Gyr_2e4',
        'unpert_sv': [round(float(x), 3) for x in sv0],
        'unpert_sw': [round(float(x), 3) for x in sw0],
        'unpert_cnt': [int(x) for x in cnt0],
        'n_trials': n_trials,
        'n_ok': int(np.sum(ok)),
        'mean_N_sub': round(float(np.mean(K_list)), 1),
        'med_abs_err_sv': round(float(np.median(diff_sv)), 4),
        'p90_abs_err_sv': round(float(np.percentile(diff_sv, 90)), 4),
        'med_bias_sv': round(float(np.median(bias_sv)), 4),
        'med_abs_err_sw': round(float(np.median(diff_sw)), 4),
        'max_vr_nl_q50_84': [round(float(x), 3) for x in np.percentile(max_nl, [50, 84])],
        'max_vr_adj_q50_84': [round(float(x), 3) for x in np.percentile(max_ad, [50, 84])],
        'mid_vr_nl_q50_84': [round(float(x), 3) for x in np.percentile(mid_nl, [50, 84])],
        'mid_vr_adj_q50_84': [round(float(x), 3) for x in np.percentile(mid_ad, [50, 84])],
        'per_bin_nl_q50': [round(float(x), 3) for x in np.median(sv_nl_all[ok], axis=0)],
        'per_bin_adj_q50': [round(float(x), 3) for x in np.median(sv_ad_all[ok], axis=0)],
        'elapsed_s': round(time.time() - t0, 1),
    }


def main():
    t_start = time.time()
    out = {
        'hierarchical_bin1_deconvolution_fit': run_hierarchical_bin1_fit(),
        'nl_6d_ctrl_m21_td500': run_nl_6d_m21_td500(),
    }
    out['total_elapsed_s'] = round(time.time() - t_start, 1)
    with open(OUT_JSON, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {OUT_JSON} in {out['total_elapsed_s']:.1f}s")
    hb = out['hierarchical_bin1_deconvolution_fit']['nib26_split_normal_2p6_p1p2_m1p4']
    nl = out['nl_6d_ctrl_m21_td500']
    print(f"  HierBin1 (Nib26 prior): s_obs={hb['s_obs_kms']} km/s, nu={hb['nu_eff']}, "
          f"rms_trunc={hb['bin15_rms_trunc_renorm']}, P(<1.604)={hb['P_lt_1p604']*100:.2f}%")
    print(f"  6D NL CTRL_H1_m21_td500: {nl['n_ok']}/{nl['n_trials']} ok, <N>={nl['mean_N_sub']}, "
          f"med|Err|={nl['med_abs_err_sv']} km/s, bias={nl['med_bias_sv']:+.4f}, "
          f"NL per-bin q50={nl['per_bin_nl_q50']}")


if __name__ == '__main__':
    main()
