"""
run_verification.py — Comprehensive verification, convergence (including one step
beyond production on EVERY axis), direct full simultaneous 6D nonlinear multi-subhalo
validation, mass-decade variance decomposition, and inference-robustness checks for PC-006475.

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 submission/run_verification.py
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
OUT_JSON = os.path.join(DATA_DIR, 'convergence_and_nl_verify.json')


def run_zero_mass_limit_check(lmc):
    """Exact limiting case: M_sub = 0 subhalos must match unperturbed stream to < 1e-12."""
    st = gp.build_base_stream(5.0, 2e4, 0, lmc, N_arm=500, dt=1.0, seed=42)
    adj = ae.build_adjoint_cache(st, lmc, M_slices=21, dt=1.0)
    lut = ae.get_tnfw_f2d_lut()
    sidx = np.array([10, 15], dtype=np.int64)
    x0 = np.array([[5.0, 5.0, 5.0], [-5.0, 3.0, 4.0]])
    v0 = np.array([[0.1, 0.1, 0.0], [0.0, -0.1, 0.1]])
    m0 = np.zeros(2, dtype=np.float64)
    rs = np.array([0.2, 0.2]); tau = np.array([1.0, 1.0]); prof = np.array([0, 1], dtype=np.int64)
    sv_a, sw_a, cnt_a = ae.eval_realization_direct_nb(
        sidx, x0, v0, m0, rs, tau, prof, lut,
        adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
        adj['pos_s'], adj['vel_s'], adj['Jv_s'], adj['act_s'], 30.0
    )
    sv_0, sw_0, cnt_0 = gp.measure_stream_stats(
        adj['phi1_0'], adj['phi2_0'], adj['vgsr_0'], st['poly_v'], st['poly_p2'], 30.0
    )
    max_diff_sv = float(np.max(np.abs(sv_a - sv_0)))
    max_diff_sw = float(np.max(np.abs(sw_a - sw_0)))
    assert max_diff_sv < 1e-12 and max_diff_sw < 1e-12
    return {'max_diff_sv': max_diff_sv, 'max_diff_sw': max_diff_sw, 'passed': True}


def run_nonlinear_6d_verification(lmc, obs_grid, obs_d0):
    """
    DIRECT FULL SIMULTANEOUS 6D NONLINEAR MULTI-SUBHALO VERIFICATION:
    Integrate identical multi-subhalo realizations using BOTH:
      (1) Exact simultaneous 6D leapfrog `integrate_stream_multi_subhalo_nb` (ZERO impulse,
          ZERO adjoint, ZERO linear superposition approximation!)
      (2) Zero-drift adjoint engine `eval_realization_direct_nb`
    across 5 regimes covering CDM, compact VLII, stripped TNFW+scatter, evolving H1, and compact spur.
    """
    print("\n--- PART 1: Direct Full Simultaneous 6D Nonlinear Multi-Subhalo Verification ---", flush=True)
    lut = ae.get_tnfw_f2d_lut()
    regimes = [
        # (name, mode, age, Msat, ptag, prof, Ar, scat, gamma, dfac, lmc_boost, add_spur, n_trials)
        ('H0_VLII_CDM_Ar1.0',      0,  5.0, 2e4, 'p20', 'vlii_hern', 1.00, 0.0, 0.0,   1.0, 1.0, False, 20),
        ('H0_VLII_Compact_Ar0.25', 0,  5.0, 2e4, 'p20', 'vlii_hern', 0.25, 0.0, 0.0,   1.0, 1.0, False, 20),
        ('H0_Ch26_TNFW_scat0.4',   0,  5.0, 2e4, 'p20', 'ch26_tnfw', 1.00, 0.4, 0.0,   0.7, 1.0, False, 20),
        ('H0_Bonaca_CompactSpur',  0,  5.0, 2e4, 'p20', 'vlii_hern', 1.00, 0.0, 0.0,   1.0, 1.0, True,  18),
        ('J1b_H1_5Gyr_g259',       1,  5.0, 2e4, 'p20', 'ch26_tnfw', 1.00, 0.4, 0.259, 0.7, 1.3, False, 16),
        ('H1_Evolved_TNFW_8Gyr',   1,  8.0, 2e4, 'p20', 'ch26_tnfw', 1.00, 0.4, 0.259, 0.7, 1.3, False, 16),
        ('J2_H1_10Gyr_g150',       1, 10.0, 2e4, 'p20', 'ch26_tnfw', 1.00, 0.4, 0.150, 0.7, 1.0, False, 14),
        ('J1_H1_10Gyr_g259',       1, 10.0, 2e4, 'p20', 'ch26_tnfw', 1.00, 0.4, 0.259, 0.7, 1.3, False, 14),
        ('J1_H1_12Gyr_g259',       1, 12.0, 2e4, 'p20', 'ch26_tnfw', 1.00, 0.4, 0.259, 0.7, 1.3, False, 12),
        ('J3_H2_8Gyr_g259',        2,  8.0, 2e4, 'p20', 'ch26_tnfw', 1.00, 0.4, 0.259, 0.7, 1.3, False, 14),
        ('H0_m21_CDM_Ar1.0',       0,  5.0, 2e4, 'm21', 'vlii_hern', 1.00, 0.0, 0.0,   1.0, 1.0, False, 16),
        ('H0_m21_Compact_Ar0.25',  0,  5.0, 2e4, 'm21', 'vlii_hern', 0.25, 0.0, 0.0,   1.0, 1.0, False, 16),
        ('M2_m21_H1_8Gyr_g259',    1,  8.0, 2e4, 'm21', 'ch26_tnfw', 1.00, 0.4, 0.259, 0.7, 1.3, False, 14),
        ('M4_m21_H2_8Gyr_g259',    2,  8.0, 2e4, 'm21', 'ch26_tnfw', 1.00, 0.4, 0.259, 0.7, 1.3, False, 12),
    ]
    out = {'unperturbed_diagnostics': {}}
    base_cache = {}
    for reg_idx, (name, mode, age, Msat, ptag, prof, Ar, scat, gamma, dfac, lmc_b, add_spur, n_trials) in enumerate(regimes):
        t0 = time.time()
        key = (mode, age, Msat, ptag)
        if key not in base_cache:
            # Use N_arm=1200 (2400 particles) & dt=0.5 Myr for exact simultaneous 6D integrations
            prog_w0 = gp.GD1_PROG_P20 if ptag == 'p20' else gp.GD1_PROG_M21
            td = -500.0 if ptag == 'p20' else -200.0
            st = gp.build_base_stream(age, Msat, mode, lmc, N_arm=1200, dt=0.5, t_dissolve_myr=td, seed=42, prog_w0=prog_w0)
            adj = ae.build_adjoint_cache(st, lmc, M_slices=81, dt=0.5)
            base_cache[key] = (st, adj)
            m0 = st['primary_mask']
            sv0, sw0, cnt0 = gp.measure_stream_stats(st['phi1'][m0], st['phi2'][m0], st['vgsr'][m0], st['poly_v'], st['poly_p2'], 30.0)
            diag_key = f'H{mode}_age{age:.0f}_M{Msat:.0e}' + ('' if ptag == 'p20' else '_m21')
            out['unperturbed_diagnostics'][diag_key] = {
                'sv_unpert': [round(float(x), 3) for x in sv0],
                'sw_unpert': [round(float(x), 3) for x in sw0],
                'rms_w_unpert': round(float(np.sqrt(np.mean(sw0**2))), 3),
                'cnt_unpert': [int(x) for x in cnt0],
            }
        st, adj = base_cache[key]

        rate_info = gp.subhalo_rate_and_cdf(
            st['prog_fwd'], st['t_age'], adj['l_seg'],
            logM_min=5.0, logM_max=9.0, b_max_fac=5.0,
            disk_factor=dfac, gamma_evol=gamma, host_mode=mode,
            lmc_boost=lmc_b, M_hm=0.0, norm=1.0
        )
        rng = np.random.default_rng(7000 + reg_idx * 97)
        sv_nl_all = np.empty((n_trials, 3))
        sv_ad_all = np.empty((n_trials, 3))
        sw_nl_all = np.empty((n_trials, 3))
        sw_ad_all = np.empty((n_trials, 3))
        t_slices = adj['t_slices']
        M_slices = len(t_slices)
        idx_keep = adj['idx_keep']
        init_xv_k = np.ascontiguousarray(st['init_xv'][idx_keep])
        strip_step_k = np.ascontiguousarray(st['strip_step'][idx_keep])

        for tr in range(n_trials):
            K = int(rng.poisson(rate_info['N_tot']))
            K_tot = K + (1 if add_spur else 0)
            sidx_a = np.empty(K_tot, dtype=np.int64)
            t0_a = np.empty(K_tot, dtype=np.float64)
            x0_a = np.empty((K_tot, 3), dtype=np.float64)
            v0_a = np.empty((K_tot, 3), dtype=np.float64)
            m_a = np.empty(K_tot, dtype=np.float64)
            rs_a = np.empty(K_tot, dtype=np.float64)
            tau_a = np.ones(K_tot, dtype=np.float64)
            pr_a = np.zeros(K_tot, dtype=np.int64)

            for k in range(K):
                lm = float(np.interp(rng.random(), rate_info['cdf_M'], rate_info['logM_grid']))
                M_k = 10.0**lm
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
                sidx_a[k] = s_i; t0_a[k] = t_slices[s_i]
                x0_a[k] = X_I; v0_a[k] = V_I; m_a[k] = M_k
                sc = float(np.exp(np.clip(rng.normal(0.0, scat), -3 * scat, 3 * scat))) if scat > 0 else 1.0
                if prof == 'vlii_hern':
                    rs_a[k] = Ar * sc * gp.rs_vlii(M_k); tau_a[k] = 1.0; pr_a[k] = 0
                else:
                    r50 = Ar * sc * gp.r50_chandra26(M_k)
                    rs_k, tau_k = ae.tnfw_rs_tau_fast(M_k, r50, mu=0.06)
                    rs_a[k] = rs_k; tau_a[k] = tau_k; pr_a[k] = 1

            if add_spur:
                k = K
                t_imp = float(rng.uniform(-1200.0, -400.0))
                s_i = int(np.clip(round((t_imp + st['t_age']) / st['t_age'] * (M_slices - 1)), 1, M_slices - 1))
                X_I, V_I = ae.sample_impact_on_slice(adj, s_i, float(rng.uniform(-38.0, -22.0)),
                                                     float(rng.uniform(0.01, 0.12)), float(rng.uniform(0, 2*np.pi)),
                                                     180.0, rng)
                sidx_a[k] = s_i; t0_a[k] = t_slices[s_i]
                x0_a[k] = X_I; v0_a[k] = V_I; m_a[k] = 2.0e7; rs_a[k] = 0.025; tau_a[k] = 1.0; pr_a[k] = 0

            # 1) Curvature-exact track-relative adjoint direct evaluation
            sv_ad, sw_ad, _ = ae.eval_realization_direct_nb(
                sidx_a, x0_a, v0_a, m_a, rs_a, tau_a, pr_a, lut,
                adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
                adj['pos_s'], adj['vel_s'], adj['Jv_s'], adj['act_s'], 30.0
            )
            # 2) Full simultaneous 6D nonlinear orbit integration (exact!)
            nl_xv = gp.integrate_stream_multi_subhalo_nb(
                st['prog_fwd'], -st['t_age'], st['nsteps'], st['dt'], strip_step_k, init_xv_k,
                st['Msat'], 0.005, st['t_diss_step'],
                st['mode'], lmc['t_lmc'], lmc['traj_lmc'], lmc['a_mw'], st['m_lmc'], st['rs_lmc'],
                x0_a, v0_a, t0_a, m_a, rs_a, tau_a, pr_a, 150.0
            )
            p1_n, p2_n, _, vr_n = gp.sim_to_gd1_obs(nl_xv)
            sv_nl, sw_nl, _ = gp.measure_stream_stats(p1_n, p2_n, vr_n, st['poly_v'], st['poly_p2'], 30.0)
            if np.all(np.isfinite(sv_nl)) and np.all(sv_ad >= 0.0):
                sv_nl_all[tr] = sv_nl; sv_ad_all[tr] = sv_ad
                sw_nl_all[tr] = sw_nl; sw_ad_all[tr] = sw_ad
            else:
                sv_nl_all[tr] = np.nan; sv_ad_all[tr] = np.nan
                sw_nl_all[tr] = np.nan; sw_ad_all[tr] = np.nan

        ok = np.all(np.isfinite(sv_nl_all), axis=1) & np.all(np.isfinite(sv_ad_all), axis=1)
        sv_nl_ok = sv_nl_all[ok]; sv_ad_ok = sv_ad_all[ok]
        sw_nl_ok = sw_nl_all[ok]; sw_ad_ok = sw_ad_all[ok]
        diff_sv = np.abs(sv_nl_ok - sv_ad_ok)
        diff_sw = np.abs(sw_nl_ok - sw_ad_ok)
        bias_sv = sv_ad_ok - sv_nl_ok
        max_nl = np.max(sv_nl_ok, axis=1)
        max_ad = np.max(sv_ad_ok, axis=1)
        out[name] = {
            'n_trials': n_trials, 'n_ok': int(np.sum(ok)),
            'mean_N_sub': round(float(rate_info['N_tot'] + (1 if add_spur else 0)), 1),
            'med_abs_err_sv_kms': round(float(np.median(diff_sv)), 4),
            'p90_abs_err_sv_kms': round(float(np.percentile(diff_sv, 90)), 4),
            'med_signed_bias_sv_kms': round(float(np.median(bias_sv)), 4),
            'med_abs_err_sw_deg': round(float(np.median(diff_sw)), 4),
            'nl_max_vr_q50_84': [round(float(x), 3) for x in np.percentile(max_nl, [50, 84])],
            'adj_max_vr_q50_84': [round(float(x), 3) for x in np.percentile(max_ad, [50, 84])],
            'nl_mid_vr_q50_84': [round(float(x), 3) for x in np.percentile(sv_nl_ok[:, 1], [50, 84])],
            'adj_mid_vr_q50_84': [round(float(x), 3) for x in np.percentile(sv_ad_ok[:, 1], [50, 84])],
            'elapsed_s': round(time.time() - t0, 1),
        }
        print(f"  [{name:23s}] {out[name]['elapsed_s']:4.1f}s | med|NL-Adj|={out[name]['med_abs_err_sv_kms']:.3f} km/s "
              f"(bias={out[name]['med_signed_bias_sv_kms']:+.3f}, w={out[name]['med_abs_err_sw_deg']:.4f} deg) | "
              f"max_vr q50/84 NL={out[name]['nl_max_vr_q50_84']} vs Adj={out[name]['adj_max_vr_q50_84']}", flush=True)
    return out


def run_convergence_tables(lmc, obs_grid, obs_d0):
    """
    PART 2: Explicit convergence tables across EVERY numerical parameter,
    strictly including ONE RESOLUTION / SAMPLE SIZE BEYOND PRODUCTION!
    Test benchmark: H0, 5 Gyr, M=2e4, vlii_hern, Model I (M_hm=0) & pure CDM on D0_fig10.
    """
    print("\n--- PART 2: Explicit Convergence Tables (Including One Step Beyond Production; D0_fig10) ---", flush=True)
    conv = {}

    def eval_config(N_arm=1800, dt=0.5, M_slices=81, b_max_fac=5.0, L_per_bin=450, N_sim=40000, seed=42):
        st = gp.build_base_stream(5.0, 2e4, 0, lmc, N_arm=N_arm, dt=dt, t_dissolve_myr=-500.0, seed=seed)
        adj = ae.build_adjoint_cache(st, lmc, M_slices=M_slices, dt=dt)
        pd = ae.build_encounter_pool(adj, profile='vlii_hern', b_max_fac=b_max_fac, L_per_bin=L_per_bin, seed=101)
        rng = np.random.default_rng(555)
        dummy_sp = np.zeros((1, 3, adj['N_keep']), dtype=np.float32)
        z0 = np.zeros(adj['N_keep'])
        _, _, cu0 = ae._measure_binned_nb(adj['phi1_0'], adj['dp2_0'], adj['dv_0'], z0, z0, z0, 30.0)
        # Pure CDM
        N_c = min(N_sim, 25000)
        lam_c = ae.compute_lam_mat(pd['lam_cdm'], np.ones(N_c), np.zeros(N_c))
        sv_c, sw_c, cnt_c = ae.simulate_batch_from_pool_nb(
            pd['pool'], pd['L_per_bin'], lam_c, np.zeros((N_c, 8)),
            adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
            dummy_sp, 0, 30.0, 701
        )
        ev_c = ae.evaluate_abc_and_exact(sv_c, sw_c, cnt_c, obs_grid, obs_d0, cnt_unpert=cu0, rng=rng)

        # Model I (M_hm=0)
        pr = ae.sample_prior('model1_cdm_shmf', N_sim, rng)
        lam_1 = ae.compute_lam_mat(pd['lam_cdm'], pr['norm'], pr['M_hm'])
        sv_1, sw_1, cnt_1 = ae.simulate_batch_from_pool_nb(
            pd['pool'], pd['L_per_bin'], lam_1, pr['log_ar_8'],
            adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
            dummy_sp, 0, 30.0, 702
        )
        ev_1 = ae.evaluate_abc_and_exact(sv_1, sw_1, cnt_1, obs_grid, obs_d0, cnt_unpert=cu0, rng=rng)
        Ar = 10.0**pr['log_ar_dec'][:, 0]
        w_cn = np.where((pr['norm'] >= 0.7) & (pr['norm'] <= 1.4), ev_1['w_rb'], 0.0)
        q_ar = ae.weighted_quantile(Ar, w_cn, [0.50, 0.68, 0.95])
        m_cmp = (Ar <= 0.35) & (pr['norm'] >= 0.7) & (pr['norm'] <= 1.4)
        bf = float(np.mean(ev_1['w_rb'][m_cmp]) / max(ev_c['mean_w_rb'], 1e-30))
        return {
            'N_keep': int(adj['N_keep']), 'N_enc_cdm': round(float(pd['N_tot_cdm']), 2),
            'cdm_max_vr_q50_84_95': [round(float(x), 3) for x in np.percentile(np.max(sv_c, axis=1), [50, 84, 95])],
            'Ar_med': round(float(q_ar[0]), 3), 'Ar_q68': round(float(q_ar[1]), 3), 'Ar_q95': round(float(q_ar[2]), 3),
            'BF_cmp_vs_cdm': round(bf, 3), 'ess_rb': round(float(ev_1['ess_rb']), 1),
        }

    # 1. Particle count N_arm (prod=1500, beyond=3000 & 4500)
    conv['N_arm'] = {}
    for na in [1000, 1500, 3000, 4500]:
        conv['N_arm'][str(na)] = eval_config(N_arm=na, dt=0.5, M_slices=81, b_max_fac=5.0, L_per_bin=450, N_sim=40000)
        print(f"  [conv N_arm={na:4d}] {conv['N_arm'][str(na)]}", flush=True)

    # 2. Timestep dt [Myr] (prod=0.5, beyond=0.25)
    conv['dt_myr'] = {}
    for dt in [2.0, 1.0, 0.5, 0.25]:
        conv['dt_myr'][str(dt)] = eval_config(N_arm=1500, dt=dt, M_slices=81, b_max_fac=5.0, L_per_bin=450, N_sim=40000)
        print(f"  [conv dt={dt:4.2f}]   {conv['dt_myr'][str(dt)]}", flush=True)

    # 3. Adjoint time slices M_slices (prod=81, beyond=161)
    conv['M_slices'] = {}
    for ms in [21, 41, 81, 161]:
        conv['M_slices'][str(ms)] = eval_config(N_arm=1500, dt=0.5, M_slices=ms, b_max_fac=5.0, L_per_bin=450, N_sim=40000)
        print(f"  [conv slices={ms:3d}] {conv['M_slices'][str(ms)]}", flush=True)

    # 4. Impact cylinder cutoff b_max_fac (prod=5.0, beyond=8.0 & 10.0)
    conv['b_max_fac'] = {}
    for bm in [3.0, 5.0, 8.0, 10.0]:
        conv['b_max_fac'][str(bm)] = eval_config(N_arm=1500, dt=0.5, M_slices=81, b_max_fac=bm, L_per_bin=450, N_sim=40000)
        print(f"  [conv bmax={bm:4.1f}]  {conv['b_max_fac'][str(bm)]}", flush=True)

    # 5. Pool size L_per_bin (prod=450, beyond=900)
    conv['L_per_bin'] = {}
    for lp in [200, 450, 900]:
        conv['L_per_bin'][str(lp)] = eval_config(N_arm=1500, dt=0.5, M_slices=81, b_max_fac=5.0, L_per_bin=lp, N_sim=40000)
        print(f"  [conv Lbin={lp:4d}]  {conv['L_per_bin'][str(lp)]}", flush=True)

    # 6. ABC sample size N_sim (up to 400k beyond prod!) & ABC tolerance eps -> 0 vs Exact RB
    st = gp.build_base_stream(5.0, 2e4, 0, lmc, N_arm=1500, dt=0.5, t_dissolve_myr=-500.0, seed=42)
    adj = ae.build_adjoint_cache(st, lmc, M_slices=81, dt=0.5)
    pd = ae.build_encounter_pool(adj, profile='vlii_hern', b_max_fac=5.0, L_per_bin=450, seed=101)
    z0 = np.zeros(adj['N_keep'])
    _, _, cu0 = ae._measure_binned_nb(adj['phi1_0'], adj['dp2_0'], adj['dv_0'], z0, z0, z0, 30.0)
    dummy_sp = np.zeros((1, 3, adj['N_keep']), dtype=np.float32)

    rng = np.random.default_rng(888)
    N_big = 400000
    pr = ae.sample_prior('model1_cdm_shmf', N_big, rng)
    lam = ae.compute_lam_mat(pd['lam_cdm'], pr['norm'], pr['M_hm'])
    sv, sw, cnt = ae.simulate_batch_from_pool_nb(
        pd['pool'], pd['L_per_bin'], lam, pr['log_ar_8'],
        adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
        dummy_sp, 0, 30.0, 909
    )
    Ar = 10.0**pr['log_ar_dec'][:, 0]

    conv['N_ABC_samples'] = {}
    for nsub in [25000, 100000, 200000, 400000]:
        ev = ae.evaluate_abc_and_exact(sv[:nsub], sw[:nsub], cnt[:nsub], obs_grid, obs_d0, cnt_unpert=cu0, eps_abc=0.30, rng=np.random.default_rng(1))
        w_cn = np.where((pr['norm'][:nsub] >= 0.7) & (pr['norm'][:nsub] <= 1.4), ev['w_rb'], 0.0)
        q_rb = ae.weighted_quantile(Ar[:nsub], w_cn, [0.50, 0.68, 0.95])
        q_all = ae.weighted_quantile(Ar[:nsub], ev['w_rb'], [0.50, 0.68, 0.95])
        conv['N_ABC_samples'][str(nsub)] = {
            'ess_rb': round(float(ev['ess_rb']), 1), 'n_abc30': int(ev['n_abc']),
            'Ar_all_q50_68_95': [round(float(x), 3) for x in q_all],
            'Ar_cdmnorm_q50_68_95': [round(float(x), 3) for x in q_rb],
        }
        print(f"  [conv N_sim={nsub:6d}] {conv['N_ABC_samples'][str(nsub)]}", flush=True)

    conv['eps_abc_vs_exact_rb'] = {}
    for eps in [0.80, 0.50, 0.35, 0.25]:
        ev = ae.evaluate_abc_and_exact(sv, sw, cnt, obs_grid, obs_d0, cnt_unpert=cu0, eps_abc=eps, rng=np.random.default_rng(2))
        m_abc = ev['abc_mask']
        q_abc = [round(float(x), 3) for x in np.percentile(Ar[m_abc], [50, 68, 95])] if np.sum(m_abc) >= 20 else [None]*3
        conv['eps_abc_vs_exact_rb'][f'eps_{eps:.2f}'] = {
            'n_abc': int(ev['n_abc']), 'acc_pct': round(float(ev['acc_abc'] * 100), 4),
            'Ar_all_q50_68_95': q_abc,
        }
        print(f"  [conv eps={eps:.2f}]   {conv['eps_abc_vs_exact_rb'][f'eps_{eps:.2f}']}", flush=True)
    ev0 = ae.evaluate_abc_and_exact(sv, sw, cnt, obs_grid, obs_d0, cnt_unpert=cu0, eps_abc=0.30, rng=np.random.default_rng(2))
    conv['eps_abc_vs_exact_rb']['exact_RB_eps0'] = {
        'ess_rb': round(float(ev0['ess_rb']), 1),
        'Ar_all_q50_68_95': [round(float(x), 3) for x in ae.weighted_quantile(Ar, ev0['w_rb'], [0.50, 0.68, 0.95])],
    }
    print(f"  [conv exact_RB]  {conv['eps_abc_vs_exact_rb']['exact_RB_eps0']}", flush=True)

    # 7. Inference filter & bin-permutation robustness checks on the same 400k draw
    conv['inference_robustness'] = {}
    for label, wmode, wmax, cu_use, perm in [
        ('prod_rms0p75_relcnt_perm',    'rms', 0.75, cu0,  True),
        ('unpermuted_bins',             'rms', 0.75, cu0,  False),
        ('strict_max0p75_literalcnt',   'max', 0.75, None, True),
        ('mid_bin_width0p75',           'mid', 0.75, cu0,  True),
        ('relaxed_rms1p00',             'rms', 1.00, cu0,  True),
    ]:
        ev = ae.evaluate_abc_and_exact(sv, sw, cnt, obs_grid, obs_d0, w_max=wmax, cnt_ratio_min=0.30,
                                       permute_bins=perm, width_mode=wmode, cnt_unpert=cu_use, rng=np.random.default_rng(3))
        w_cn = np.where((pr['norm'] >= 0.7) & (pr['norm'] <= 1.4), ev['w_rb'], 0.0)
        q_all = ae.weighted_quantile(Ar, ev['w_rb'], [0.50, 0.68, 0.95])
        q_cn = ae.weighted_quantile(Ar, w_cn, [0.50, 0.68, 0.95])
        conv['inference_robustness'][label] = {
            'n_valid_pct': round(float(ev['n_valid'] / N_big * 100), 1),
            'ess_rb': round(float(ev['ess_rb']), 1),
            'Ar_all_q50_68_95': [round(float(x), 3) for x in q_all],
            'Ar_cdmnorm_q50_68_95': [round(float(x), 3) for x in q_cn],
        }
        print(f"  [robust {label:26s}] {conv['inference_robustness'][label]}", flush=True)

    # 8. Per-mass-decade heating variance decomposition (directly explains Model II-Free!)
    print("\n--- PART 3: Per-Mass-Decade Heating Variance Decomposition ---", flush=True)
    dec_out = {}
    sv0_base, _, _ = ae._measure_binned_nb(adj['phi1_0'], adj['dp2_0'], adj['dv_0'], z0, z0, z0, 30.0)
    var0 = float(np.mean(sv0_base**2))
    for Ar_val in [1.0, 0.30, 0.15]:
        dec_out[f'Ar_{Ar_val:.2f}'] = {}
        N_d = 12000
        for d_name, b_slice in [('1e5-1e6', slice(0, 2)), ('1e6-1e7', slice(2, 4)),
                                ('1e7-1e8', slice(4, 6)), ('1e8-1e9', slice(6, 8)), ('all_1e5-1e9', slice(0, 8))]:
            lam_d = np.zeros((N_d, 8), dtype=np.float64)
            lam_d[:, b_slice] = pd['lam_cdm'][b_slice]
            lar_d = np.full((N_d, 8), np.log10(Ar_val))
            sv_d, _, _ = ae.simulate_batch_from_pool_nb(
                pd['pool'], pd['L_per_bin'], lam_d, lar_d,
                adj['phi1_0'], adj['dp2_0'], adj['dv_0'],
                dummy_sp, 0, 30.0, 4000 + int(Ar_val * 100)
            )
            excess_var = float(np.mean(sv_d**2) - var0)
            max_q = [round(float(x), 3) for x in np.percentile(np.max(sv_d, axis=1), [50, 84, 95])]
            dec_out[f'Ar_{Ar_val:.2f}'][d_name] = {
                'N_enc': round(float(np.sum(pd['lam_cdm'][b_slice])), 2),
                'mean_excess_var_kms2': round(max(excess_var, 0.0), 4),
                'max_vr_q50_84_95': max_q,
            }
        tot_v = max(dec_out[f'Ar_{Ar_val:.2f}']['all_1e5-1e9']['mean_excess_var_kms2'], 1e-9)
        for d_name in ['1e5-1e6', '1e6-1e7', '1e7-1e8', '1e8-1e9']:
            dec_out[f'Ar_{Ar_val:.2f}'][d_name]['frac_of_total_var'] = round(
                dec_out[f'Ar_{Ar_val:.2f}'][d_name]['mean_excess_var_kms2'] / tot_v, 4
            )
        print(f"  [decade var Ar={Ar_val:.2f}] frac=[5-6:{dec_out[f'Ar_{Ar_val:.2f}']['1e5-1e6']['frac_of_total_var']*100:.1f}%, "
              f"6-7:{dec_out[f'Ar_{Ar_val:.2f}']['1e6-1e7']['frac_of_total_var']*100:.1f}%, "
              f"7-8:{dec_out[f'Ar_{Ar_val:.2f}']['1e7-1e8']['frac_of_total_var']*100:.1f}%, "
              f"8-9:{dec_out[f'Ar_{Ar_val:.2f}']['1e8-1e9']['frac_of_total_var']*100:.1f}%]", flush=True)
    conv['mass_decade_variance'] = dec_out
    return conv


def main():
    t0 = time.time()
    assert gp.run_profile_unit_tests()
    max_rel = ae.run_impulse_unit_tests()
    lmc = gp.load_lmc_tracks(os.path.join(DATA_DIR, 'lmc_mw_tracks.npz'))
    obs = np.load(os.path.join(DATA_DIR, 'obs_posteriors.npz'))
    obs_grid = obs['sgrid']
    obs_d0 = obs['D0_fig10']

    out = {
        'benchmark_dataset': 'D0_fig10',
        'profile_unit_tests': True,
        'tnfw_lut_max_rel_err': float(max_rel),
        'zero_mass_limit': run_zero_mass_limit_check(lmc),
        'nonlinear_6d_verification': run_nonlinear_6d_verification(lmc, obs_grid, obs_d0),
        'convergence_and_robustness': run_convergence_tables(lmc, obs_grid, obs_d0),
    }
    out['total_elapsed_s'] = round(time.time() - t0, 1)
    with open(OUT_JSON, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"\n=== ALL VERIFICATION & CONVERGENCE CHECKS COMPLETED in {out['total_elapsed_s']:.1f}s -> {OUT_JSON} ===", flush=True)


if __name__ == '__main__':
    main()
