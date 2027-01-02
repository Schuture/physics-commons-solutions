"""
run_ablation.py — Full controlled factorial ablation & evolved-CDM refit of GD-1
radial-velocity dispersion kinematics (PC-006475).

Runs 24 factorial cells (averaged over bin order) across the digitized Nibauer+26
Fig. 10 marginal posterior histograms (`D0_fig10`, whose middle-bin histogram edge
lies at 1.604 km/s; see `run_review_diagnostics.py` for tail sensitivity and
observed-bin-order controls), legacy split-normal approximation (`D0_nib26`), and
homogeneous DESI DR2 (`D1_ap` spatial aperture, `D2_pm1` + velocity-blind
astrometric cocoon cut, `D3_pm2d`, and no-binary upper bounds) for two assumed
stream histories (`p20`: phi1_prog=+20 deg, t_diss=-500/-1500 Myr; `m21`:
phi1_prog=-21 deg, t_diss=-200 Myr), plus the Carlberg+26 age-heating calibration
curve and exact prior-vs-posterior decomposition (Model I, Model II monotonic
sequential & triangle-uniform, and Model II-Free).

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 run_ablation.py
"""
import os
import sys
import json
import time
import gc
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

import gd1_physics as gp
import adjoint_engine as ae

DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
OUT_JSON = os.path.join(DATA_DIR, 'ablation_results.json')

# Reference f_sub,CDM (Aquarius/VLII Einasto, M in [1e5, 1e9], M_vir=1.3e12 Msun)
F_SUB_CDM = 0.0745


def summarize_dataset_fits(
    sv_cdm, sw_cdm, cnt_cdm, cu_cdm,
    sv_m1, sw_m1, cnt_m1, cu_m1, pr_m1,
    sv_m1c, sw_m1c, cnt_m1c, cu_m1c, pr_m1c,
    sv_m2, sw_m2, cnt_m2, cu_m2, pr_m2,
    sv_m2f, sw_m2f, cnt_m2f, cu_m2f, pr_m2f,
    obs_grid, obs_dict, ref_profile,
    width_mode='rms', w_max=0.75, cnt_ratio_min=0.30, eps_abc=0.30, permute_bins=True,
    datasets=('D0_fig10', 'D0_nib26', 'D1_ap', 'D2_pm1', 'D3_pm2d')
):
    """Evaluate fixed-CDM, Model I, Model I (CDM SHMF), Model II, and Model II-Free on all datasets."""
    out = {}
    rng = np.random.default_rng(2026)

    # Precompute pure-CDM kinematics summary (dataset-independent)
    w_cdm_rms = np.sqrt(np.mean(sw_cdm * sw_cdm, axis=1))
    max_sv_cdm = np.max(sv_cdm, axis=1)
    mid_sv_cdm = sv_cdm[:, 1]
    cdm_kin = {
        'N_cdm_sim': int(sv_cdm.shape[0]),
        'mid_vr_q': [float(x) for x in np.percentile(mid_sv_cdm[mid_sv_cdm >= 0], [16, 50, 84, 95])],
        'max_vr_q': [float(x) for x in np.percentile(max_sv_cdm[max_sv_cdm >= 0], [16, 50, 84, 95])],
        'rms_w_q': [float(x) for x in np.percentile(w_cdm_rms[w_cdm_rms < 50], [16, 50, 84, 95])],
        'P_mid_gt_3p6_thin': float(np.mean((mid_sv_cdm > 3.6) & (w_cdm_rms < w_max))),
        'P_max_gt_3p6_thin': float(np.mean((max_sv_cdm > 3.6) & (w_cdm_rms < w_max))),
        'P_max_gt_4p0_thin': float(np.mean((max_sv_cdm > 4.0) & (w_cdm_rms < w_max))),
        'P_max_gt_3p0_thin': float(np.mean((max_sv_cdm > 3.0) & (w_cdm_rms < w_max))),
    }
    out['cdm_kinematics'] = cdm_kin

    for dname in datasets:
        pdf3 = obs_dict[dname]
        ev_c = ae.evaluate_abc_and_exact(sv_cdm, sw_cdm, cnt_cdm, obs_grid, pdf3,
                                         w_max=w_max, cnt_ratio_min=cnt_ratio_min, eps_abc=eps_abc,
                                         permute_bins=permute_bins, width_mode=width_mode, cnt_unpert=cu_cdm, rng=rng)
        ev_1 = ae.evaluate_abc_and_exact(sv_m1, sw_m1, cnt_m1, obs_grid, pdf3,
                                         w_max=w_max, cnt_ratio_min=cnt_ratio_min, eps_abc=eps_abc,
                                         permute_bins=permute_bins, width_mode=width_mode, cnt_unpert=cu_m1, rng=rng)
        ev_1c = ae.evaluate_abc_and_exact(sv_m1c, sw_m1c, cnt_m1c, obs_grid, pdf3,
                                          w_max=w_max, cnt_ratio_min=cnt_ratio_min, eps_abc=eps_abc,
                                          permute_bins=permute_bins, width_mode=width_mode, cnt_unpert=cu_m1c, rng=rng)
        ev_2 = ae.evaluate_abc_and_exact(sv_m2, sw_m2, cnt_m2, obs_grid, pdf3,
                                         w_max=w_max, cnt_ratio_min=cnt_ratio_min, eps_abc=eps_abc,
                                         permute_bins=permute_bins, width_mode=width_mode, cnt_unpert=cu_m2, rng=rng)
        ev_2f = ae.evaluate_abc_and_exact(sv_m2f, sw_m2f, cnt_m2f, obs_grid, pdf3,
                                          w_max=w_max, cnt_ratio_min=cnt_ratio_min, eps_abc=eps_abc,
                                          permute_bins=permute_bins, width_mode=width_mode, cnt_unpert=cu_m2f, rng=rng)

        # Model I (constant A_r, free M_hm & f_sub) + Model I (M_hm=0, constant A_r)
        Ar_1 = 10.0**pr_m1['log_ar_dec'][:, 0]
        Ar_1c = 10.0**pr_m1c['log_ar_dec'][:, 0]
        fsub_1c = pr_m1c['norm'] * F_SUB_CDM

        # Bayes factor: compact (Ar <= 0.35, norm near CDM [0.7, 1.4]) vs reference CDM (norm=1, Ar=1)
        m_cmp = (Ar_1c <= 0.35) & (pr_m1c['norm'] >= 0.7) & (pr_m1c['norm'] <= 1.4)
        w_cmp = float(np.mean(ev_1c['w_rb'][m_cmp])) if np.any(m_cmp) else np.nan
        bf_cmp_vs_cdm = float(w_cmp / max(ev_c['mean_w_rb'], 1e-30))
        # Bayes factor: full compact-allowed Model I (M_hm=0) vs pure reference CDM (Ar=1, norm=1)
        bf_m1c_vs_cdm = float(ev_1c['mean_w_rb'] / max(ev_c['mean_w_rb'], 1e-30))

        # Exact posterior quantiles for A_r in Model I (free M_hm) and Model I (M_hm=0)
        qs = [0.05, 0.16, 0.50, 0.68, 0.84, 0.95]
        Ar1_q = ae.weighted_quantile(Ar_1, ev_1['w_rb'], qs)
        Ar1c_q = ae.weighted_quantile(Ar_1c, ev_1c['w_rb'], qs)
        # Also restrict Model I (M_hm=0) to CDM normalization band norm in [0.7, 1.4]
        w_1c_cdmnorm = np.where((pr_m1c['norm'] >= 0.7) & (pr_m1c['norm'] <= 1.4), ev_1c['w_rb'], 0.0)
        Ar1c_cdmnorm_q = ae.weighted_quantile(Ar_1c, w_1c_cdmnorm, qs)
        # ABC quantiles at eps=0.50 (high-N) and eps=0.30
        Ar1c_abc30 = [float(x) for x in np.percentile(Ar_1c[ev_1c['abc_mask']], [16, 50, 68, 84, 95])] if ev_1c['n_abc'] >= 20 else [None]*5

        # Posterior P(A_r < 1.0) in Model I (M_hm=0, norm in [0.7, 1.4])
        p_ar_lt_1_cdmnorm = float(np.sum(w_1c_cdmnorm[Ar_1c < 1.0]) / max(np.sum(w_1c_cdmnorm), 1e-30))
        p_ar_lt_1_all = float(np.sum(ev_1c['w_rb'][Ar_1c < 1.0]) / max(np.sum(ev_1c['w_rb']), 1e-30))

        # Model II (monotonic broken power-law) and Model II-Free (independent per-decade)
        # Extract 68% and 95% UPPER limits on A_r (= 68% and 95% LOWER limits on c_-2) at M_200 = 1e5, 1e6, 1e7, 1e8
        m2_c2 = {}
        m2f_c2 = {}
        for di, logM in enumerate([5, 6, 7, 8]):
            M200 = 10.0**logM
            # Model II monotonic
            ar2 = 10.0**pr_m2['log_ar_dec'][:, di]
            q2 = ae.weighted_quantile(ar2, ev_2['w_rb'], [0.50, 0.68, 0.95])
            c2_50 = ae.ar_to_c_m2_at_M200(M200, q2[0], ref_profile)
            c2_68 = ae.ar_to_c_m2_at_M200(M200, q2[1], ref_profile)
            c2_95 = ae.ar_to_c_m2_at_M200(M200, q2[2], ref_profile)
            # Also at CDM norm [0.7, 1.4]
            w2_cn = np.where((pr_m2['norm'] >= 0.7) & (pr_m2['norm'] <= 1.4), ev_2['w_rb'], 0.0)
            q2_cn = ae.weighted_quantile(ar2, w2_cn, [0.50, 0.68, 0.95])
            c2_68_cn = ae.ar_to_c_m2_at_M200(M200, q2_cn[1], ref_profile)
            c2_95_cn = ae.ar_to_c_m2_at_M200(M200, q2_cn[2], ref_profile)
            m2_c2[f'1e{logM}'] = {
                'Ar_q50': float(q2[0]), 'Ar_q68': float(q2[1]), 'Ar_q95': float(q2[2]),
                'c2_med': float(c2_50), 'c2_68LL': float(c2_68), 'c2_95LL': float(c2_95),
                'c2_68LL_cdmnorm': float(c2_68_cn), 'c2_95LL_cdmnorm': float(c2_95_cn),
            }

            # Model II-Free (unrestricted per-decade)
            ar2f = 10.0**pr_m2f['log_ar_dec'][:, di]
            q2f = ae.weighted_quantile(ar2f, ev_2f['w_rb'], [0.50, 0.68, 0.95])
            c2f_50 = ae.ar_to_c_m2_at_M200(M200, q2f[0], ref_profile)
            c2f_68 = ae.ar_to_c_m2_at_M200(M200, q2f[1], ref_profile)
            c2f_95 = ae.ar_to_c_m2_at_M200(M200, q2f[2], ref_profile)
            w2f_cn = np.where((pr_m2f['norm'] >= 0.7) & (pr_m2f['norm'] <= 1.4), ev_2f['w_rb'], 0.0)
            q2f_cn = ae.weighted_quantile(ar2f, w2f_cn, [0.50, 0.68, 0.95])
            c2f_68_cn = ae.ar_to_c_m2_at_M200(M200, q2f_cn[1], ref_profile)
            c2f_95_cn = ae.ar_to_c_m2_at_M200(M200, q2f_cn[2], ref_profile)
            m2f_c2[f'1e{logM}'] = {
                'Ar_q50': float(q2f[0]), 'Ar_q68': float(q2f[1]), 'Ar_q95': float(q2f[2]),
                'c2_med': float(c2f_50), 'c2_68LL': float(c2f_68), 'c2_95LL': float(c2f_95),
                'c2_68LL_cdmnorm': float(c2f_68_cn), 'c2_95LL_cdmnorm': float(c2f_95_cn),
            }

        # Model I constant-A_r converted to c_-2 at 1e5, 1e6, 1e7 (both native profile & equivalent-Hernquist at same r_50)
        eq_prof = 'ch26_hern' if 'ch26' in ref_profile else 'vlii_hern'
        m1c_c2 = {}
        for logM in [5, 6, 7]:
            M200 = 10.0**logM
            m1c_c2[f'1e{logM}'] = {
                'c2_68LL': float(ae.ar_to_c_m2_at_M200(M200, Ar1c_q[3], ref_profile)),
                'c2_95LL': float(ae.ar_to_c_m2_at_M200(M200, Ar1c_q[5], ref_profile)),
                'c2_68LL_cdmnorm': float(ae.ar_to_c_m2_at_M200(M200, Ar1c_cdmnorm_q[3], ref_profile)),
                'c2_95LL_cdmnorm': float(ae.ar_to_c_m2_at_M200(M200, Ar1c_cdmnorm_q[5], ref_profile)),
                'c2_68LL_eqHern_cdmnorm': float(ae.ar_to_c_m2_at_M200(M200, Ar1c_cdmnorm_q[3], eq_prof)),
                'c2_95LL_eqHern_cdmnorm': float(ae.ar_to_c_m2_at_M200(M200, Ar1c_cdmnorm_q[5], eq_prof)),
            }

        # Cocoon-allowing width check (w_max=1.25 deg) for D0_fig10, D0_nib26 & D2_pm1
        coc_check = None
        if dname in ('D0_fig10', 'D0_nib26', 'D2_pm1'):
            ev_c_w = ae.evaluate_abc_and_exact(sv_cdm, sw_cdm, cnt_cdm, obs_grid, pdf3,
                                               w_max=1.25, cnt_ratio_min=cnt_ratio_min, eps_abc=eps_abc,
                                               permute_bins=permute_bins, width_mode=width_mode, cnt_unpert=cu_cdm, rng=rng)
            ev_1c_w = ae.evaluate_abc_and_exact(sv_m1c, sw_m1c, cnt_m1c, obs_grid, pdf3,
                                                w_max=1.25, cnt_ratio_min=cnt_ratio_min, eps_abc=eps_abc,
                                                permute_bins=permute_bins, width_mode=width_mode, cnt_unpert=cu_m1c, rng=rng)
            w_cn_w = np.where((pr_m1c['norm'] >= 0.7) & (pr_m1c['norm'] <= 1.4), ev_1c_w['w_rb'], 0.0)
            q_w = ae.weighted_quantile(Ar_1c, w_cn_w, [0.16, 0.50, 0.68, 0.95])
            w_cmp_w = float(np.mean(ev_1c_w['w_rb'][m_cmp])) if np.any(m_cmp) else np.nan
            coc_check = {
                'BF_cmp_vs_cdm_w1p25': float(w_cmp_w / max(ev_c_w['mean_w_rb'], 1e-30)),
                'Ar_cdmnorm_q16_50_68_95_w1p25': [float(x) for x in q_w],
                'P_Ar_lt_1_w1p25': float(np.sum(w_cn_w[Ar_1c < 1.0]) / max(np.sum(w_cn_w), 1e-30)),
            }

        out[dname] = {
            'cdm_mean_w_rb': float(ev_c['mean_w_rb']),
            'cdm_acc_abc': float(ev_c['acc_abc']),
            'cdm_ess_rb': float(ev_c['ess_rb']),
            'BF_compact0p35_vs_cdm': bf_cmp_vs_cdm,
            'BF_m1c_vs_cdm': bf_m1c_vs_cdm,
            'm1_ess_rb': float(ev_1['ess_rb']),
            'm1_Ar_q': [float(x) for x in Ar1_q],  # [05, 16, 50, 68, 84, 95]
            'm1c_ess_rb': float(ev_1c['ess_rb']),
            'm1c_n_abc': int(ev_1c['n_abc']),
            'm1c_Ar_q': [float(x) for x in Ar1c_q],
            'm1c_Ar_cdmnorm_q': [float(x) for x in Ar1c_cdmnorm_q],
            'm1c_Ar_abc30_q': Ar1c_abc30,
            'm1c_P_Ar_lt_1_all': p_ar_lt_1_all,
            'm1c_P_Ar_lt_1_cdmnorm': p_ar_lt_1_cdmnorm,
            'm1c_fsub_q16_50_84': [float(x) for x in ae.weighted_quantile(fsub_1c, ev_1c['w_rb'], [0.16, 0.50, 0.84])],
            'm1c_c2': m1c_c2,
            'm2_ess_rb': float(ev_2['ess_rb']),
            'm2_c2': m2_c2,
            'm2f_ess_rb': float(ev_2f['ess_rb']),
            'm2f_c2': m2f_c2,
            'cocoon_w1p25': coc_check,
        }
    return out


def run_cell_on_pools(
    cell_name, model_specs, adj_dict, pool_dict, spur_dict,
    obs_grid, obs_dict, ref_profile,
    N_cdm_per=10000, N_prior_per=20000,
    disk_scale=1.0, use_spur_key=None,
    datasets=('D0_fig10', 'D0_nib26', 'D1_ap', 'D2_pm1', 'D3_pm2d'),
    seed_base=10000
):
    """Run batched forward simulations across all base stream models in `model_specs` and pool them."""
    t0 = time.time()
    # Collectors
    sv_c_l, sw_c_l, cn_c_l, cu_c_l = [], [], [], []
    sv_1_l, sw_1_l, cn_1_l, cu_1_l, pr_1_l = [], [], [], [], []
    sv_1c_l, sw_1c_l, cn_1c_l, cu_1c_l, pr_1c_l = [], [], [], [], []
    sv_2_l, sw_2_l, cn_2_l, cu_2_l, pr_2_l = [], [], [], [], []
    sv_2f_l, sw_2f_l, cn_2f_l, cu_2f_l, pr_2f_l = [], [], [], [], []

    n_enc_cdm_list = []
    for m_idx, spec in enumerate(model_specs):
        adj = adj_dict[spec]
        pd = pool_dict[spec]
        lam_cdm = pd['lam_cdm'] * disk_scale
        n_enc_cdm_list.append(float(np.sum(lam_cdm)))

        # Unperturbed bin counts for survival check
        z_empty = np.zeros(adj['N_keep'], dtype=np.float64)
        _, _, cu0 = ae._measure_binned_nb(
            adj['phi1_0'], adj['dp2_0'], adj['dv_0'], z_empty, z_empty, z_empty, 30.0
        )

        if use_spur_key is not None:
            sp_pool = spur_dict[(spec, use_spur_key)]
            use_sp = 1
        else:
            sp_pool = np.zeros((1, 3, adj['N_keep']), dtype=np.float32)
            use_sp = 0

        rng = np.random.default_rng(seed_base + m_idx * 97)
        for tag_idx, (tag, N_run, sv_l, sw_l, cn_l, cu_l, pr_l) in enumerate([
            ('fixed_cdm', N_cdm_per, sv_c_l, sw_c_l, cn_c_l, cu_c_l, None),
            ('model1', N_prior_per, sv_1_l, sw_1_l, cn_1_l, cu_1_l, pr_1_l),
            ('model1_cdm_shmf', N_prior_per, sv_1c_l, sw_1c_l, cn_1c_l, cu_1c_l, pr_1c_l),
            ('model2', N_prior_per, sv_2_l, sw_2_l, cn_2_l, cu_2_l, pr_2_l),
            ('model2_free', N_prior_per, sv_2f_l, sw_2f_l, cn_2f_l, cu_2f_l, pr_2f_l),
        ]):
            pr = ae.sample_prior(tag, N_run, rng)
            lam_mat = ae.compute_lam_mat(lam_cdm, pr['norm'], pr['M_hm'])
            s_seed = int(seed_base + m_idx * 1009 + tag_idx * 10007) & 0x7FFFFFFF
            sv, sw, cnt = ae.simulate_batch_from_pool_nb(
                pd['pool'], pd['L_per_bin'], lam_mat, pr['log_ar_8'],
                adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
                sp_pool, use_sp, 30.0, s_seed
            )
            sv_l.append(sv); sw_l.append(sw); cn_l.append(cnt)
            cu_l.append(np.repeat(cu0[None, :], N_run, axis=0))
            if pr_l is not None:
                pr_l.append(pr)

    def cat_pr(plist):
        out_p = {}
        for k in ['norm', 'M_hm', 'log_ar_dec']:
            out_p[k] = np.concatenate([p[k] for p in plist], axis=0)
        return out_p

    res = summarize_dataset_fits(
        np.vstack(sv_c_l), np.vstack(sw_c_l), np.vstack(cn_c_l), np.vstack(cu_c_l),
        np.vstack(sv_1_l), np.vstack(sw_1_l), np.vstack(cn_1_l), np.vstack(cu_1_l), cat_pr(pr_1_l),
        np.vstack(sv_1c_l), np.vstack(sw_1c_l), np.vstack(cn_1c_l), np.vstack(cu_1c_l), cat_pr(pr_1c_l),
        np.vstack(sv_2_l), np.vstack(sw_2_l), np.vstack(cn_2_l), np.vstack(cu_2_l), cat_pr(pr_2_l),
        np.vstack(sv_2f_l), np.vstack(sw_2f_l), np.vstack(cn_2f_l), np.vstack(cu_2f_l), cat_pr(pr_2f_l),
        obs_grid, obs_dict, ref_profile,
        datasets=datasets
    )
    res['meta'] = {
        'cell': cell_name, 'n_base_models': len(model_specs),
        'N_total_per_prior': int(N_prior_per * len(model_specs)),
        'N_total_cdm': int(N_cdm_per * len(model_specs)),
        'mean_N_enc_cdm': float(np.mean(n_enc_cdm_list)),
        'ref_profile': ref_profile,
        'elapsed_s': round(time.time() - t0, 1),
    }
    # Quick diagnostic summary line on digitized D0_fig10 & D2_pm1
    d0 = res['D0_fig10']
    d2 = res['D2_pm1']
    print(f"[{cell_name:24s}] {res['meta']['elapsed_s']:5.1f}s | <N_enc>={res['meta']['mean_N_enc_cdm']:5.1f} | "
          f"CDM max={np.round(res['cdm_kinematics']['max_vr_q'][1:],2)} | "
          f"D0_f10: BF={d0['BF_compact0p35_vs_cdm']:5.2f}, M1c68={d0['m1c_Ar_cdmnorm_q'][3]:.2f}, "
          f"M2=[{d0['m2_c2']['1e5']['c2_68LL']:.0f},{d0['m2_c2']['1e6']['c2_68LL']:.0f},{d0['m2_c2']['1e7']['c2_68LL']:.0f}] | "
          f"D2: BF={d2['BF_compact0p35_vs_cdm']:4.2f}, M2=[{d2['m2_c2']['1e5']['c2_68LL']:.0f},{d2['m2_c2']['1e6']['c2_68LL']:.0f},{d2['m2_c2']['1e7']['c2_68LL']:.0f}]",
          flush=True)
    return res


def compute_prior_only_baselines():
    """Exact prior-only 68%/95% lower limits on c_-2 for Model I, Model II (seq & tri), and Model II-Free."""
    rng = np.random.default_rng(777)
    N = 400000
    l_min, l_max = np.log10(0.1), np.log10(2.0)
    lm_eval = np.array([5.0, 6.0, 7.0, 8.0])[None, :]
    out = {}
    for ref_prof in ['vlii_hern', 'ch26_hern', 'ch26_tnfw']:
        out[ref_prof] = {}
        for mtype in ['model1_cdm_shmf', 'model2', 'model2_tri', 'model2_free']:
            if mtype == 'model2_tri':
                a1 = rng.uniform(l_min, l_max, N)
                a2 = rng.uniform(5.0, 9.0, N)
                u1 = rng.uniform(0.0, 1.0, N)
                u2 = rng.uniform(0.0, 1.0, N)
                alp1 = np.maximum(u1, u2)
                alp2 = np.minimum(u1, u2)
                lar_dec = np.clip(np.where(lm_eval < a2[:, None],
                                           a1[:, None] + alp1[:, None] * (lm_eval - a2[:, None]),
                                           a1[:, None] + alp2[:, None] * (lm_eval - a2[:, None])),
                                  l_min, l_max)
                pr = {'log_ar_dec': lar_dec}
            else:
                pr = ae.sample_prior(mtype, N, rng)
            out[ref_prof][mtype] = {}
            for di, logM in enumerate([5, 6, 7, 8]):
                M200 = 10.0**logM
                ar = 10.0**pr['log_ar_dec'][:, di]
                q50, q68, q95 = np.percentile(ar, [50, 68, 95])
                out[ref_prof][mtype][f'1e{logM}'] = {
                    'Ar_q50': float(q50), 'Ar_q68': float(q68), 'Ar_q95': float(q95),
                    'frac_at_floor': float(np.mean(ar <= 0.1005)),
                    'c2_med': float(ae.ar_to_c_m2_at_M200(M200, q50, ref_prof)),
                    'c2_68LL': float(ae.ar_to_c_m2_at_M200(M200, q68, ref_prof)),
                    'c2_95LL': float(ae.ar_to_c_m2_at_M200(M200, q95, ref_prof)),
                }
        # Also record reference CDM (Ar=1.0) c_-2 values
        out[ref_prof]['ref_cdm_c2'] = {
            f'1e{logM}': float(ae.ar_to_c_m2_at_M200(10.0**logM, 1.0, ref_prof))
            for logM in [5, 6, 7, 8]
        }
    return out


def main():
    t_start = time.time()
    assert gp.run_profile_unit_tests()
    max_rel_lut = ae.run_impulse_unit_tests()
    print(f"=== PC-006475 Factorial Ablation Suite === (TNFW LUT max rel err = {max_rel_lut:.2e})", flush=True)

    lmc = gp.load_lmc_tracks(os.path.join(DATA_DIR, 'lmc_mw_tracks.npz'))
    obs_npz = np.load(os.path.join(DATA_DIR, 'obs_posteriors.npz'))
    obs_grid = obs_npz['sgrid']
    obs_dict = {k: obs_npz[k] for k in obs_npz.files if k != 'sgrid'}

    results = {
        'prior_only': compute_prior_only_baselines(),
        'cells': {},
        'age_heating_curve': {},
        'sensitivity_checks': {},
    }

    # Helper to build base stream + adjoint cache
    def build_adjs(specs, N_arm=1500, dt=0.5, M_slices=81):
        adjs = {}
        t0 = time.time()
        for spec in specs:
            mode, age, Msat, ptag = spec
            prog_w0 = gp.GD1_PROG_P20 if ptag == 'p20' else gp.GD1_PROG_M21
            # For 3.5 Gyr 2e4 at +20 deg, use N_arm=2500 and t_diss=-1500 Myr so [-60,-40] is populated;
            # For phi1_prog=-21 deg, use t_diss=-500 Myr (matches StreamSculptor GD1_progenitor.npy cleanly)
            if ptag == 'm21_200':
                td = -200.0
                na = N_arm
            elif ptag == 'm21':
                td = -500.0
                na = N_arm
            elif age <= 3.6 and Msat < 5e4:
                td = -1500.0
                na = 2500
            else:
                td = -500.0
                na = N_arm
            st = gp.build_base_stream(age, Msat, mode, lmc, N_arm=na, dt=dt, t_dissolve_myr=td, seed=42, prog_w0=prog_w0)
            adjs[spec] = ae.build_adjoint_cache(st, lmc, M_slices=M_slices, dt=dt)
        print(f"  Built {len(specs)} base+adjoint caches in {time.time()-t0:.1f}s", flush=True)
        return adjs

    def build_pools(adjs, specs, **kw):
        t0 = time.time()
        p = {sp: ae.build_encounter_pool(adjs[sp], seed=1001 + i * 37, **kw) for i, sp in enumerate(specs)}
        print(f"  Built {len(specs)} pools ({kw.get('profile')}, scat={kw.get('sigma_ln_r',0)}, g={kw.get('gamma_evol',0)}) in {time.time()-t0:.1f}s", flush=True)
        return p

    # =========================================================================
    # BLOCK 1: STATIC HOST H0 (A0 baseline, A1a-d Chandra+26, A3a 10-12 Gyr, A4a-b Spur, A5 DESI DR2)
    # =========================================================================
    print("\n--- BLOCK 1: Static Host H0 (Baseline, Chandra+26 Tidal Evolution, Age 10-12, Spur, DESI DR2) ---", flush=True)
    specs_H0_nib = [(0, a, m, 'p20') for a in [3.5, 5.0, 8.0] for m in [2e4, 1e5]]
    specs_H0_ext = [(0, a, m, 'p20') for a in [10.0, 12.0] for m in [2e4, 1e5]]
    specs_H0_all = specs_H0_nib + specs_H0_ext
    adjs_H0 = build_adjs(specs_H0_all)

    # Pool 1: Unstripped VLII Hernquist (no scatter)
    pools_H0_vlii = build_pools(adjs_H0, specs_H0_all, profile='vlii_hern', sigma_ln_r=0.0,
                                disk_factor=1.0, gamma_evol=0.0, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    all_dsets = ('D0_fig10', 'D0_nib26', 'D1_ap', 'D2_pm1', 'D3_pm2d', 'D1_ap_nobin', 'D2_pm1_nobin')
    results['cells']['A0_baseline'] = run_cell_on_pools(
        'A0_baseline', specs_H0_nib, adjs_H0, pools_H0_vlii, {},
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=8000, N_prior_per=18000,
        datasets=all_dsets, seed_base=11000
    )
    results['cells']['A3a_old_10_12'] = run_cell_on_pools(
        'A3a_old_10_12', specs_H0_all, adjs_H0, pools_H0_vlii, {},
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=6000, N_prior_per=12000, seed_base=12000
    )

    # Record H0 VLII age-heating curve (per age, M=2e4 and 1e5)
    results['age_heating_curve']['H0_vlii'] = {}
    for age in [3.5, 5.0, 8.0, 10.0, 12.0]:
        for Msat in [2e4, 1e5]:
            sp = (0, age, Msat, 'p20')
            adj = adjs_H0[sp]; pd = pools_H0_vlii[sp]
            N_c = 8000
            lam = ae.compute_lam_mat(pd['lam_cdm'], np.ones(N_c), np.zeros(N_c))
            sv, sw, cnt = ae.simulate_batch_from_pool_nb(
                pd['pool'], pd['L_per_bin'], lam, np.zeros((N_c, 8)),
                adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
                np.zeros((1, 3, adj['N_keep']), dtype=np.float32), 0, 30.0, 8000 + int(age * 100)
            )
            results['age_heating_curve']['H0_vlii'][f'age{age}_M{Msat:.0e}'] = {
                'N_enc': float(pd['N_tot_cdm']),
                'mid_vr_q50_84_95': [float(x) for x in np.percentile(sv[:, 1], [50, 84, 95])],
                'max_vr_q50_84_95': [float(x) for x in np.percentile(np.max(sv, axis=1), [50, 84, 95])],
            }

    # Lever (d) on H0 baseline: Conditioned single spur encounter (CDM-stripped & Bonaca-compact)
    spurs_H0 = {}
    for sp in specs_H0_nib:
        spurs_H0[(sp, 'cdm_stripped')] = ae.build_spur_pool(adjs_H0[sp], spur_mode='cdm_stripped', L_spur=1000, seed=5001)
        spurs_H0[(sp, 'bonaca_compact')] = ae.build_spur_pool(adjs_H0[sp], spur_mode='bonaca_compact', L_spur=1000, seed=5002)
    results['cells']['A4a_spur_cdm'] = run_cell_on_pools(
        'A4a_spur_cdm', specs_H0_nib, adjs_H0, pools_H0_vlii, spurs_H0,
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=8000, N_prior_per=15000,
        use_spur_key='cdm_stripped', seed_base=13000
    )
    results['cells']['A4b_spur_bonaca'] = run_cell_on_pools(
        'A4b_spur_bonaca', specs_H0_nib, adjs_H0, pools_H0_vlii, spurs_H0,
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=8000, N_prior_per=15000,
        use_spur_key='bonaca_compact', seed_base=14000
    )
    del pools_H0_vlii, spurs_H0; gc.collect()

    # Lever (a): Chandra+26 stripped Hernquist (no scatter, then scatter=0.4), then TNFW (disk=1.0 & disk=0.70)
    pools_H0_ch_h0 = build_pools(adjs_H0, specs_H0_nib, profile='ch26_hern', sigma_ln_r=0.0,
                                 disk_factor=1.0, gamma_evol=0.0, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    results['cells']['A1a_ch26_hern'] = run_cell_on_pools(
        'A1a_ch26_hern', specs_H0_nib, adjs_H0, pools_H0_ch_h0, {},
        obs_grid, obs_dict, 'ch26_hern', N_cdm_per=8000, N_prior_per=15000, seed_base=15000
    )
    del pools_H0_ch_h0; gc.collect()

    pools_H0_ch_hs = build_pools(adjs_H0, specs_H0_nib, profile='ch26_hern', sigma_ln_r=0.4,
                                 disk_factor=1.0, gamma_evol=0.0, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    results['cells']['A1b_ch26_hern_scat'] = run_cell_on_pools(
        'A1b_ch26_hern_scat', specs_H0_nib, adjs_H0, pools_H0_ch_hs, {},
        obs_grid, obs_dict, 'ch26_hern', N_cdm_per=8000, N_prior_per=15000, seed_base=16000
    )
    del pools_H0_ch_hs; gc.collect()

    pools_H0_tnfw = build_pools(adjs_H0, specs_H0_all, profile='ch26_tnfw', sigma_ln_r=0.4,
                                disk_factor=1.0, gamma_evol=0.0, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    results['cells']['A1c_ch26_tnfw_nodisk'] = run_cell_on_pools(
        'A1c_ch26_tnfw_nodisk', specs_H0_nib, adjs_H0, pools_H0_tnfw, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=8000, N_prior_per=15000, disk_scale=1.0, seed_base=17000
    )
    results['cells']['A1d_ch26_tnfw_disk70'] = run_cell_on_pools(
        'A1d_ch26_tnfw_disk70', specs_H0_nib, adjs_H0, pools_H0_tnfw, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=8000, N_prior_per=15000, disk_scale=0.70, seed_base=18000
    )
    # Age-heating curve for static Ch26 TNFW (disk=0.70)
    results['age_heating_curve']['H0_ch26_tnfw_d70'] = {}
    for age in [3.5, 5.0, 8.0, 10.0, 12.0]:
        for Msat in [2e4, 1e5]:
            sp = (0, age, Msat, 'p20')
            adj = adjs_H0[sp]; pd = pools_H0_tnfw[sp]
            N_c = 8000
            lam = ae.compute_lam_mat(pd['lam_cdm'] * 0.70, np.ones(N_c), np.zeros(N_c))
            sv, sw, cnt = ae.simulate_batch_from_pool_nb(
                pd['pool'], pd['L_per_bin'], lam, np.zeros((N_c, 8)),
                adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
                np.zeros((1, 3, adj['N_keep']), dtype=np.float32), 0, 30.0, 8500 + int(age * 100)
            )
            results['age_heating_curve']['H0_ch26_tnfw_d70'][f'age{age}_M{Msat:.0e}'] = {
                'N_enc': float(pd['N_tot_cdm'] * 0.70),
                'mid_vr_q50_84_95': [float(x) for x in np.percentile(sv[:, 1], [50, 84, 95])],
                'max_vr_q50_84_95': [float(x) for x in np.percentile(np.max(sv, axis=1), [50, 84, 95])],
            }
    del pools_H0_tnfw, adjs_H0; gc.collect()

    # Lever (c2): Progenitor location phi1=-21 deg (early-dissolved)
    print("\n--- BLOCK 1b: Progenitor Location Systematic (phi1_prog = -21 deg) ---", flush=True)
    specs_m21 = [(0, a, m, 'm21') for a in [5.0, 8.0] for m in [2e4, 1e5]]
    adjs_m21 = build_adjs(specs_m21)
    pools_m21 = build_pools(adjs_m21, specs_m21, profile='vlii_hern', sigma_ln_r=0.0,
                            disk_factor=1.0, gamma_evol=0.0, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    results['cells']['A3b_prog_m21'] = run_cell_on_pools(
        'A3b_prog_m21', specs_m21, adjs_m21, pools_m21, {},
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=8000, N_prior_per=15000, seed_base=19000
    )
    del pools_m21, adjs_m21; gc.collect()

    # =========================================================================
    # BLOCK 2: GROWING MW + INFALLING LMC HOST H1 (A2a-c, J1, J2, J4)
    # =========================================================================
    print("\n--- BLOCK 2: Growing MW + LMC Host H1 (Evolving Rates & Full Joint Evolved CDM) ---", flush=True)
    specs_H1_nib = [(1, a, m, 'p20') for a in [3.5, 5.0, 8.0] for m in [2e4, 1e5]]
    specs_H1_10 = specs_H1_nib + [(1, 10.0, m, 'p20') for m in [2e4, 1e5]]
    specs_H1_all = specs_H1_10 + [(1, 12.0, m, 'p20') for m in [2e4, 1e5]]
    adjs_H1 = build_adjs(specs_H1_all)

    # A2a: H1 smooth growth + LMC only (static subhalo rate)
    pools_H1_stat = build_pools(adjs_H1, specs_H1_nib, profile='vlii_hern', sigma_ln_r=0.0,
                                disk_factor=1.0, gamma_evol=0.0, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    results['cells']['A2a_H1_static_rate'] = run_cell_on_pools(
        'A2a_H1_static_rate', specs_H1_nib, adjs_H1, pools_H1_stat, {},
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=8000, N_prior_per=15000, seed_base=20000
    )
    del pools_H1_stat; gc.collect()

    # A2b: H1 + Carlberg+26 gamma=0.259 + LMC boost 1.3 (VLII profile)
    pools_H1_g259 = build_pools(adjs_H1, specs_H1_nib, profile='vlii_hern', sigma_ln_r=0.0,
                                disk_factor=1.0, gamma_evol=0.259, lmc_boost=1.3, b_max_fac=5.0, L_per_bin=450)
    results['cells']['A2b_H1_evol_g259'] = run_cell_on_pools(
        'A2b_H1_evol_g259', specs_H1_nib, adjs_H1, pools_H1_g259, {},
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=8000, N_prior_per=15000, seed_base=21000
    )
    del pools_H1_g259; gc.collect()

    # A2c: H1 + conservative gamma=0.15 + LMC boost 1.15 (VLII profile)
    pools_H1_g150 = build_pools(adjs_H1, specs_H1_nib, profile='vlii_hern', sigma_ln_r=0.0,
                                disk_factor=1.0, gamma_evol=0.15, lmc_boost=1.15, b_max_fac=5.0, L_per_bin=450)
    results['cells']['A2c_H1_evol_g150'] = run_cell_on_pools(
        'A2c_H1_evol_g150', specs_H1_nib, adjs_H1, pools_H1_g150, {},
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=8000, N_prior_per=15000, seed_base=22000
    )
    del pools_H1_g150; gc.collect()

    # J1: FULL EVOLVED CDM (H1 + Ch26 TNFW + scatter=0.4 + disk=0.70 + gamma=0.259 + lmc_boost=1.3 + ages 3.5-12)
    pools_H1_joint = build_pools(adjs_H1, specs_H1_all, profile='ch26_tnfw', sigma_ln_r=0.4,
                                 disk_factor=0.70, gamma_evol=0.259, lmc_boost=1.3, b_max_fac=5.0, L_per_bin=450)
    results['cells']['J1_joint_evolved_cdm'] = run_cell_on_pools(
        'J1_joint_evolved_cdm', specs_H1_all, adjs_H1, pools_H1_joint, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=6000, N_prior_per=12000,
        datasets=all_dsets, seed_base=23000
    )
    # Also J1 restricted to Nibauer+26's original age range {3.5, 5, 8} Gyr (separates age 10-12 from tidal+evol!)
    results['cells']['J1b_joint_ages3p5_8'] = run_cell_on_pools(
        'J1b_joint_ages3p5_8', specs_H1_nib, adjs_H1, pools_H1_joint, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=8000, N_prior_per=15000,
        datasets=all_dsets, seed_base=23500
    )
    # Age-heating curve for full evolved CDM (H1 + Ch26 TNFW + disk=0.70 + gamma=0.259 + LMC boost)
    results['age_heating_curve']['H1_evolved_cdm'] = {}
    for age in [3.5, 5.0, 8.0, 10.0, 12.0]:
        for Msat in [2e4, 1e5]:
            sp = (1, age, Msat, 'p20')
            adj = adjs_H1[sp]; pd = pools_H1_joint[sp]
            N_c = 8000
            lam = ae.compute_lam_mat(pd['lam_cdm'], np.ones(N_c), np.zeros(N_c))
            sv, sw, cnt = ae.simulate_batch_from_pool_nb(
                pd['pool'], pd['L_per_bin'], lam, np.zeros((N_c, 8)),
                adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
                np.zeros((1, 3, adj['N_keep']), dtype=np.float32), 0, 30.0, 9000 + int(age * 100)
            )
            results['age_heating_curve']['H1_evolved_cdm'][f'age{age}_M{Msat:.0e}'] = {
                'N_enc': float(pd['N_tot_cdm']),
                'mid_vr_q50_84_95': [float(x) for x in np.percentile(sv[:, 1], [50, 84, 95])],
                'max_vr_q50_84_95': [float(x) for x in np.percentile(np.max(sv, axis=1), [50, 84, 95])],
            }

    # J4: FULL EVOLVED CDM + CONDITIONED SPUR (stripped-CDM spur & Bonaca-compact spur)
    spurs_H1 = {}
    for sp in specs_H1_all:
        spurs_H1[(sp, 'cdm_stripped')] = ae.build_spur_pool(adjs_H1[sp], spur_mode='cdm_stripped', L_spur=1000, seed=6001)
        spurs_H1[(sp, 'bonaca_compact')] = ae.build_spur_pool(adjs_H1[sp], spur_mode='bonaca_compact', L_spur=1000, seed=6002)
    results['cells']['J4a_joint_spur_cdm'] = run_cell_on_pools(
        'J4a_joint_spur_cdm', specs_H1_all, adjs_H1, pools_H1_joint, spurs_H1,
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=6000, N_prior_per=12000,
        use_spur_key='cdm_stripped', datasets=all_dsets, seed_base=24000
    )
    results['cells']['J4b_joint_spur_bonaca'] = run_cell_on_pools(
        'J4b_joint_spur_bonaca', specs_H1_all, adjs_H1, pools_H1_joint, spurs_H1,
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=6000, N_prior_per=12000,
        use_spur_key='bonaca_compact', datasets=all_dsets, seed_base=25000
    )
    del pools_H1_joint, spurs_H1; gc.collect()

    # J2: CONSERVATIVE EVOLVED CDM (gamma=0.15, no LMC boost, disk=0.70, ages 3.5-10 excluding 12 Gyr)
    pools_H1_cons = build_pools(adjs_H1, specs_H1_10, profile='ch26_tnfw', sigma_ln_r=0.4,
                                disk_factor=0.70, gamma_evol=0.15, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    results['cells']['J2_joint_conservative'] = run_cell_on_pools(
        'J2_joint_conservative', specs_H1_10, adjs_H1, pools_H1_cons, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=6000, N_prior_per=12000,
        datasets=all_dsets, seed_base=26000
    )
    del pools_H1_cons, adjs_H1; gc.collect()

    # =========================================================================
    # BLOCK 3: TRIAXIAL GROWING MW + LMC HOST H2 (A2d, J3)
    # =========================================================================
    print("\n--- BLOCK 3: Triaxial Growing MW + LMC Host H2 ---", flush=True)
    specs_H2 = [(2, a, m, 'p20') for a in [5.0, 8.0, 10.0] for m in [2e4, 1e5]]
    adjs_H2 = build_adjs(specs_H2)
    pools_H2_vlii = build_pools(adjs_H2, specs_H2, profile='vlii_hern', sigma_ln_r=0.0,
                                disk_factor=1.0, gamma_evol=0.259, lmc_boost=1.3, b_max_fac=5.0, L_per_bin=450)
    results['cells']['A2d_H2_triax_evol'] = run_cell_on_pools(
        'A2d_H2_triax_evol', specs_H2, adjs_H2, pools_H2_vlii, {},
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=6000, N_prior_per=12000, seed_base=27000
    )
    del pools_H2_vlii; gc.collect()

    pools_H2_joint = build_pools(adjs_H2, specs_H2, profile='ch26_tnfw', sigma_ln_r=0.4,
                                 disk_factor=0.70, gamma_evol=0.259, lmc_boost=1.3, b_max_fac=5.0, L_per_bin=450)
    results['cells']['J3_joint_triax'] = run_cell_on_pools(
        'J3_joint_triax', specs_H2, adjs_H2, pools_H2_joint, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=6000, N_prior_per=12000,
        datasets=all_dsets, seed_base=28000
    )
    del pools_H2_joint, adjs_H2; gc.collect()

    # =========================================================================
    # BLOCK 4: PROGENITOR AT phi1=-21 DEG (GD1_progenitor.npy, t_diss=-200 Myr)
    # Full Static Control & Evolved-CDM Suite (M0..M4)
    # =========================================================================
    print("\n--- BLOCK 4: m21 Progenitor (GD1_progenitor.npy, t_diss=-200 Myr) Static & Evolved-CDM Suite ---", flush=True)
    specs_m21_H0 = [(0, a, m, 'm21_200') for a in [3.5, 5.0, 8.0] for m in [2e4, 1e5]]
    adjs_m21_H0 = build_adjs(specs_m21_H0)
    pools_m21_vlii = build_pools(adjs_m21_H0, specs_m21_H0, profile='vlii_hern', sigma_ln_r=0.0,
                                 disk_factor=1.0, gamma_evol=0.0, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    results['cells']['M0_m21_baseline'] = run_cell_on_pools(
        'M0_m21_baseline', specs_m21_H0, adjs_m21_H0, pools_m21_vlii, {},
        obs_grid, obs_dict, 'vlii_hern', N_cdm_per=8000, N_prior_per=20000,
        datasets=all_dsets, seed_base=31000
    )
    del pools_m21_vlii; gc.collect()

    pools_m21_tnfw = build_pools(adjs_m21_H0, specs_m21_H0, profile='ch26_tnfw', sigma_ln_r=0.4,
                                 disk_factor=0.70, gamma_evol=0.0, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    results['cells']['M1_m21_ch26_tnfw_d70'] = run_cell_on_pools(
        'M1_m21_ch26_tnfw_d70', specs_m21_H0, adjs_m21_H0, pools_m21_tnfw, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=8000, N_prior_per=16000,
        datasets=all_dsets, seed_base=32000
    )
    del pools_m21_tnfw, adjs_m21_H0; gc.collect()

    specs_m21_H1_nib = [(1, a, m, 'm21_200') for a in [3.5, 5.0, 8.0] for m in [2e4, 1e5]]
    specs_m21_H1_10 = specs_m21_H1_nib + [(1, 10.0, m, 'm21_200') for m in [2e4, 1e5]]
    adjs_m21_H1 = build_adjs(specs_m21_H1_10)
    pools_m21_j1b = build_pools(adjs_m21_H1, specs_m21_H1_nib, profile='ch26_tnfw', sigma_ln_r=0.4,
                                disk_factor=0.70, gamma_evol=0.259, lmc_boost=1.3, b_max_fac=5.0, L_per_bin=450)
    results['cells']['M2_m21_J1b_ages3p5_8'] = run_cell_on_pools(
        'M2_m21_J1b_ages3p5_8', specs_m21_H1_nib, adjs_m21_H1, pools_m21_j1b, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=8000, N_prior_per=16000,
        datasets=all_dsets, seed_base=33000
    )
    del pools_m21_j1b; gc.collect()

    pools_m21_j2 = build_pools(adjs_m21_H1, specs_m21_H1_10, profile='ch26_tnfw', sigma_ln_r=0.4,
                               disk_factor=0.70, gamma_evol=0.15, lmc_boost=1.0, b_max_fac=5.0, L_per_bin=450)
    results['cells']['M3_m21_J2_conservative'] = run_cell_on_pools(
        'M3_m21_J2_conservative', specs_m21_H1_10, adjs_m21_H1, pools_m21_j2, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=6000, N_prior_per=14000,
        datasets=all_dsets, seed_base=34000
    )
    del pools_m21_j2, adjs_m21_H1; gc.collect()

    specs_m21_H2 = [(2, a, m, 'm21_200') for a in [5.0, 8.0, 10.0] for m in [2e4, 1e5]]
    adjs_m21_H2 = build_adjs(specs_m21_H2)
    pools_m21_j3 = build_pools(adjs_m21_H2, specs_m21_H2, profile='ch26_tnfw', sigma_ln_r=0.4,
                               disk_factor=0.70, gamma_evol=0.259, lmc_boost=1.3, b_max_fac=5.0, L_per_bin=450)
    results['cells']['M4_m21_J3_triax'] = run_cell_on_pools(
        'M4_m21_J3_triax', specs_m21_H2, adjs_m21_H2, pools_m21_j3, {},
        obs_grid, obs_dict, 'ch26_tnfw', N_cdm_per=6000, N_prior_per=14000,
        datasets=all_dsets, seed_base=35000
    )
    del pools_m21_j3, adjs_m21_H2; gc.collect()

    results['total_elapsed_s'] = round(time.time() - t_start, 1)
    with open(OUT_JSON, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\n=== ALL {len(results['cells'])} FACTORIAL CELLS COMPLETED in {results['total_elapsed_s']:.1f}s -> {OUT_JSON} ===", flush=True)


if __name__ == '__main__':
    main()
