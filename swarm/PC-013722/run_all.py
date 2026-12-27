"""End-to-end reproducible pipeline for PC-013722.

Usage:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 run_all.py

Outputs (all in outputs/ and figures/):
  - summary.json                 (all main numbers, controlled dilute splits, convergence, sensitivity)
  - chang_refsdal_convergence.csv
  - conditional_vs_mu_galaxy.csv
  - conditional_vs_mu_cluster.csv
  - gw231123_vs_mu.csv
  - stellar_field_results.csv
  - stellar_field_convergence.csv
  - sensitivity_table.csv
  - mass_sheet_sensitivity.csv
  - asymptotic_3img_check.csv
  - three_image_corner_check.csv
  - three_image_box_sensitivity.csv
  - embedded_binary_check.json
  - figures/fig1_conditional_vs_mu.png
  - figures/fig2_gw231123_prior_odds_vs_mu.png
  - figures/fig3_stellar_field_and_3img.png
"""
from __future__ import annotations
import csv
import json
import os
import sys
import time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import cosmo_pop as cp
import chang_refsdal as cr
import stellar_field as sf
import prior_odds as po


OUT_DIR = os.path.join(HERE, 'outputs')
FIG_DIR = os.path.join(HERE, 'figures')
os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


def write_csv(path: str, rows: list[dict]):
    if not rows:
        return
    with open(path, 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


def main():
    t0 = time.time()
    print("[1/7] Loading cosmology, GWTC-5.0 population, O4 PSDs, PBH/BH bounds, macro-lenses...")
    pop = cp.BBHPopulation()
    det_lo = cp.O4DetectorNetwork(os.path.join(HERE, 'data', 'aligo_O4low.txt'), snr_thresh=12.0)
    det_hi = cp.O4DetectorNetwork(os.path.join(HERE, 'data', 'aligo_O4high.txt'), snr_thresh=12.0)
    gal = cp.GalaxySISPopulation()
    cl = cp.ClusterNFWPopulation()
    bounds = po.load_pbh_bh_bounds()

    # 1. Exact Chang-Refsdal grid across log-spaced mu_macro in [2.2, 1000]
    # Include exact kappa_*|mu| = 1 boundaries: mu = 1/0.15 = 6.6667 (galaxy) and mu = 100 (cluster)!
    print("[2/7] Generating exact Chang-Refsdal cross-section grid (N=600x600, smooth sinh quadrature, 19 mu points)...")
    mu_grid = np.array([
        2.2, 2.6, 3.2, 4.0, 5.0, 1.0 / 0.15, 7.0, 10.0, 15.0, 22.0,
        32.0, 48.0, 75.0, 100.0, 150.0, 220.0, 320.0, 550.0, 1000.0
    ])
    cr_data = cr.generate_cr_grid(mu_grid, N1=600, N2=600, n_bins=72, use_sinh=True)

    # 2. Grid & domain convergence table (INCLUDING high-mu=100, 320 checks & finer N=1200x1200!)
    print("[3/7] Running Chang-Refsdal convergence, exact 3-image corner, and rounding-box checks...")
    bins_conv = np.geomspace(1e-2, 300.0, 73)
    m_grid_conv = np.geomspace(0.08, 30.0, 120)
    df_star_conv = po.chabrier_remnant_mass_pdf(m_grid_conv, f_rem_mass=0.20, m_bh_max=27.0)
    lb_c = np.log10(bins_conv)
    dl_c = np.diff(lb_c)
    T_ms_c = cp.T_E_1MSUN * 1e3 * 2.0 * m_grid_conv  # z_L = 1.0 diagnostic
    conv_rows = []
    for br, mu_c in [('I', 30.0), ('I', 75.0), ('I', 100.0), ('I', 320.0), ('II', 30.0)]:
        k = 0.5 * (1.0 - 1.0 / mu_c) if br == 'I' else 0.5 * (1.0 + 1.0 / mu_c)
        a = 1.0 - 2.0 * k
        y1m = 3.5 if br == 'I' else max(4.0, 2.5 / np.sqrt(abs(a)) + 1.5)
        y2m = max(4.0, 2.5 / np.sqrt(abs(a)) + 1.5) if br == 'I' else 3.5
        for N in [150, 300, 600, 1200]:
            r = cr.compute_cr_catalog(a, 1.0, y1m, y2m, N, N, bins_conv, use_sinh=True)
            A_m2 = po.integrate_binned_dphi_vec(r[2], lb_c, dl_c, 15.0 / T_ms_c, 28.0 / T_ms_c)
            tau2 = (0.15 / np.pi) * mu_c * float(np.trapezoid(A_m2 * df_star_conv, np.log(m_grid_conv)))
            A_m3 = po.integrate_binned_dphi_vec(r[5], lb_c, dl_c, 15.0 / T_ms_c, 28.0 / T_ms_c)
            tau3 = (0.15 / np.pi) * mu_c * float(np.trapezoid(A_m3 * df_star_conv, np.log(m_grid_conv)))
            conv_rows.append({
                'branch': br, 'mu_macro': mu_c, 'domain': '1x', 'N': N,
                'A4': float(r[10]), 'A_2broad': float(r[0].sum()),
                'A_2gw': float(r[2].sum()), 'A_2gw_sp': float(r[3].sum()),
                'A_3any': float(r[4].sum()), 'A_3ssd': float(r[5].sum()),
                'A_3full': float(r[6].sum()), 'max_r_ssd': float(r[13]),
                'tau_2gw_stars_zL1': tau2, 'tau_3ssd_stars_zL1': tau3,
                'A_3dss': float(r[11]), 'A_3dss_r': float(r[12]), 'max_r_dss': float(r[14]),
            })
        # Doubled domain check at N=600
        r2 = cr.compute_cr_catalog(a, 1.0, 2.0 * y1m, 2.0 * y2m, 600, 600, bins_conv, use_sinh=True)
        A_m2 = po.integrate_binned_dphi_vec(r2[2], lb_c, dl_c, 15.0 / T_ms_c, 28.0 / T_ms_c)
        tau2 = (0.15 / np.pi) * mu_c * float(np.trapezoid(A_m2 * df_star_conv, np.log(m_grid_conv)))
        A_m3 = po.integrate_binned_dphi_vec(r2[5], lb_c, dl_c, 15.0 / T_ms_c, 28.0 / T_ms_c)
        tau3 = (0.15 / np.pi) * mu_c * float(np.trapezoid(A_m3 * df_star_conv, np.log(m_grid_conv)))
        conv_rows.append({
            'branch': br, 'mu_macro': mu_c, 'domain': '2x', 'N': 600,
            'A4': float(r2[10]), 'A_2broad': float(r2[0].sum()),
            'A_2gw': float(r2[2].sum()), 'A_2gw_sp': float(r2[3].sum()),
            'A_3any': float(r2[4].sum()), 'A_3ssd': float(r2[5].sum()),
            'A_3full': float(r2[6].sum()), 'max_r_ssd': float(r2[13]),
            'tau_2gw_stars_zL1': tau2, 'tau_3ssd_stars_zL1': tau3,
            'A_3dss': float(r2[11]), 'A_3dss_r': float(r2[12]), 'max_r_dss': float(r2[14]),
        })
    write_csv(os.path.join(OUT_DIR, 'chang_refsdal_convergence.csv'), conv_rows)

    # Exact closed-form 3-image corner verification, rounding sensitivity, erratum check, and off-axis check
    corner_rows = []
    for label, m21, m31 in [
        ('NRSur_exact_corner',     0.490, 0.0100),
        ('NRSur_mu21_0p495_edge',  0.495, 0.0100),
        ('NRSur_mu31_0p0095_edge', 0.490, 0.0095),
        ('NRSur_round_2dec_edge',  0.495, 0.0050),
        ('NRSur_mu21_0p500_edge',  0.500, 0.0100),
        ('XPNR_mu21_0p520_edge',   0.520, 0.0100),
        ('Relaxed_corner',         0.520, 0.0050),
        ('NRSur_median',           0.270, 0.0400),
    ]:
        c = cr.exact_type1_corner(m21, m31)
        corner_rows.append({
            'case': label, 'y2': 0.0, 'a_over_b': c['a_over_b'], 'mu_SIS': 1.0 / c['a_over_b'],
            'y1': c['y1'], 'mu21': c['mu21'], 'mu31': c['mu31'],
            'dphi21': c['dphi21'], 'dphi32': c['dphi32'], 'r': c['r'],
        })
    # Erratum check at previously misquoted a/b = 0.013167 with mu21 = 0.49 on y2 = 0:
    _, c_err = cr.find_y1_for_mu21_y2zero(0.013167, 0.49)
    corner_rows.append({
        'case': 'erratum_check_ab_0p013167', 'y2': 0.0, 'a_over_b': c_err['a_over_b'],
        'mu_SIS': 1.0 / c_err['a_over_b'], 'y1': c_err['y1'], 'mu21': c_err['mu21'],
        'mu31': c_err['mu31'], 'dphi21': c_err['dphi21'], 'dphi32': c_err['dphi32'], 'r': c_err['r'],
    })
    # Off-axis y2 > 0 check keeping (mu21, mu31) = (0.49, 0.01) exact:
    for row_oa in cr.check_off_axis_corner(0.49, 0.01, y2_vals=(1e-3, 1e-2, 5e-2, 0.1, 0.2, 0.5)):
        corner_rows.append({
            'case': f"off_axis_y2_{row_oa['y2']:.4g}", 'y2': row_oa['y2'],
            'a_over_b': row_oa['a_over_b'], 'mu_SIS': row_oa['mu_SIS'],
            'y1': row_oa['y1'], 'mu21': row_oa['mu21'], 'mu31': row_oa['mu31'],
            'dphi21': row_oa['dphi21'], 'dphi32': row_oa['dphi32'], 'r': row_oa['r'],
        })
    r1_thresholds = cr.find_r1_thresholds()
    write_csv(os.path.join(OUT_DIR, 'three_image_corner_check.csv'), corner_rows)

    # Ultra-fine smooth sinh-coordinate scan near a/b = 0.01332 (mu_macro ~ 75.1) for exact vs rounding vs relaxed boxes
    asymp_rows = []
    for a_t in [0.10, 0.05, 0.03, 0.02, 0.015, 0.01332, 0.012, 0.010, 0.007, 0.003, 0.001]:
        y2_scan = max(4.0, 2.5 / np.sqrt(a_t) + 1.5)
        r_ex = cr.compute_cr_catalog(a_t, 1.0, 3.5, y2_scan, 900, 900, bins_conv,
                                     m21_lo=0.12, m21_hi=0.49, m31_lo=0.01, m31_hi=0.09, r_lo=1.0, r_hi=3.0,
                                     use_sinh=True)
        r_ed = cr.compute_cr_catalog(a_t, 1.0, 3.5, y2_scan, 800, 800, bins_conv,
                                     m21_lo=0.12, m21_hi=0.495, m31_lo=0.01, m31_hi=0.09, r_lo=1.0, r_hi=3.0,
                                     use_sinh=True)
        r_rl = cr.compute_cr_catalog(a_t, 1.0, 3.5, y2_scan, 800, 800, bins_conv,
                                     m21_lo=0.10, m21_hi=0.52, m31_lo=0.005, m31_hi=0.10, r_lo=1.0, r_hi=3.0,
                                     use_sinh=True)
        asymp_rows.append({
            'a_over_b': a_t, 'mu_SIS': 1.0 / a_t,
            'A_3ssd_NRSur90': float(r_ex[5].sum()),
            'A_3full_NRSur90': float(r_ex[6].sum()),
            'max_r_NRSur90': float(r_ex[13]),
            'A_3full_mu21_0p495': float(r_ed[6].sum()),
            'max_r_mu21_0p495': float(r_ed[13]),
            'A_3ssd_relaxed': float(r_rl[5].sum()),
            'A_3full_relaxed': float(r_rl[6].sum()),
            'max_r_relaxed': float(r_rl[13]),
        })
    write_csv(os.path.join(OUT_DIR, 'asymptotic_3img_check.csv'), asymp_rows)

    box_sens_rows = po.compute_three_image_box_sensitivity(bounds, pop, gal, cl, N1=600, N2=500)
    write_csv(os.path.join(OUT_DIR, 'three_image_box_sensitivity.csv'), box_sens_rows)

    # 3. Conditional tables vs mu_macro (galaxy & cluster)
    print("[4/7] Computing conditional probabilities vs mu_macro (galaxy & cluster)...")
    cond_gal = po.compute_conditional_vs_mu(cr_data, bounds, kappa_star=0.15, z_L=0.5, is_cluster=False)
    cond_cl = po.compute_conditional_vs_mu(cr_data, bounds, kappa_star=0.01, z_L=0.5, is_cluster=True)
    gal_rows = [dict(branch=b, **row) for b in ('I', 'II') for row in cond_gal[b]]
    cl_rows = [dict(branch=b, **row) for b in ('I', 'II') for row in cond_cl[b]]
    write_csv(os.path.join(OUT_DIR, 'conditional_vs_mu_galaxy.csv'), gal_rows)
    write_csv(os.path.join(OUT_DIR, 'conditional_vs_mu_cluster.csv'), cl_rows)

    # 4. Marginal & GW231123-conditioned prior odds (with MC convergence check + O4high check)
    print("[5/7] Computing marginal event-level and GW231123-conditioned prior odds...")
    iso_bm = po.compute_isolated_pm_benchmarks(pop, bounds)
    main_res = po.compute_marginal_and_gw231123_odds(
        cr_data, bounds, pop, det_lo, gal, cl,
        kappa_star_gal=0.15, kappa_star_cl=0.01, n_mc_event=80000, n_z_sl=40, seed=202612
    )
    # Also check O4high PSD sensitivity for event-level odds
    o4h_res = po.compute_marginal_and_gw231123_odds(
        cr_data, bounds, pop, det_hi, gal, cl,
        kappa_star_gal=0.15, kappa_star_cl=0.01, n_mc_event=40000, n_z_sl=30, seed=202613
    )
    # MC convergence table for event-level odds (10k, 40k, 80k, 160k -> finer beyond relied-upon 80k!)
    mc_conv_rows = []
    for nmc, nz in [(10000, 20), (40000, 30), (80000, 40), (160000, 60)]:
        rc = po.compute_marginal_and_gw231123_odds(
            cr_data, bounds, pop, det_lo, gal, cl,
            kappa_star_gal=0.15, kappa_star_cl=0.01, n_mc_event=nmc, n_z_sl=nz, seed=202612
        )
        mc_conv_rows.append({
            'n_mc': nmc, 'n_z_sl': nz,
            'R_U_det': rc['R_U_det_yr'],
            'R_SL_gal_I': rc['environments']['galaxy']['R_SL_det_yr']['I'],
            'R_SL_gal_II': rc['environments']['galaxy']['R_SL_det_yr']['II'],
            'ev_gal_I_2gw_stars': rc['environments']['galaxy']['event_prior_odds']['stars_rem']['I_2_gw'],
            'ev_gal_I_2broad_stars': rc['environments']['galaxy']['event_prior_odds']['stars_rem']['I_2_broad'],
            'gw_gal_I_2gw_stars': rc['environments']['galaxy']['gw231123']['I']['configs']['2_gw']['stars_rem_total'],
            'gw_gal_I_2gw_bh': rc['environments']['galaxy']['gw231123']['I']['configs']['2_gw']['bh_all_total'],
        })
    write_csv(os.path.join(OUT_DIR, 'mc_convergence.csv'), mc_conv_rows)

    # Save gw231123 differential vs mu table (including kappa_*|mu| and controlled-dilute flag)
    gw_mu_rows = []
    for env in ('galaxy', 'cluster'):
        for br in ('I', 'II'):
            d = main_res['environments'][env]['gw231123'][br]
            for im, mu_m in enumerate(d['mu_grid']):
                ksmu = d['kappa_star_mu'][im]
                gw_mu_rows.append({
                    'env': env, 'branch': br, 'mu_macro': mu_m,
                    'kappa_star_mu': ksmu,
                    'in_controlled_dilute': bool(ksmu <= 1.0 + 1e-9),
                    'z_S': d['z_S'][im], 'm1_src': d['m1_src'][im], 'm2_src': d['m2_src'][im],
                    'source_ratio': d['source_ratio'][im],
                    'source_mass_fac': d['source_mass_fac'][im],
                    'source_zvol_fac': d['source_zvol_fac'][im],
                    'source_spin_fac': d['source_spin_fac'][im],
                    'dtau_SL_dlog10mu': d['dtau_SL_dlog10mu'][im],
                    'Pi_SL_only_dlog10mu': d['Pi_SL_only_dlog10mu'][im],
                    'Pi_2gw_stars_dlog10mu': d['configs']['2_gw']['stars_rem_dlog10mu'][im],
                    'Pi_2gw_pbh_strict_dlog10mu': d['configs']['2_gw']['pbh_strict_dlog10mu'][im],
                    'Pi_2gw_bh_all_dlog10mu': d['configs']['2_gw']['bh_all_dlog10mu'][im],
                    'p_cond_2gw_stars': d['configs']['2_gw']['stars_rem_p_cond'][im],
                    'p_cond_2broad_stars': d['configs']['2_broad']['stars_rem_p_cond'][im],
                    'p_cond_3ssd_stars': d['configs']['3_ssd']['stars_rem_p_cond'][im],
                })
    write_csv(os.path.join(OUT_DIR, 'gw231123_vs_mu.csv'), gw_mu_rows)

    # Sensitivity suite & mass-sheet sensitivity (kappa/gamma = 0.5, 1.0, 1.5)
    sens_rows = po.compute_sensitivity_suite(cr_data, bounds, gal, cl)
    write_csv(os.path.join(OUT_DIR, 'sensitivity_table.csv'), sens_rows)

    ms_rows = []
    for cog in (0.5, 1.0, 1.5):
        cr_ms = cr.generate_cr_grid(mu_grid, N1=250, N2=250, n_bins=72, kappa_over_gamma=cog)
        res_ms = po.compute_marginal_and_gw231123_odds(
            cr_ms, bounds, pop, det_lo, gal, cl,
            kappa_star_gal=0.15, n_mc_event=10000, n_z_sl=20, seed=555
        )
        g = res_ms['environments']['galaxy']['gw231123']
        ms_rows.append({
            'kappa_over_gamma': cog,
            'I_2gw_stars': g['I']['configs']['2_gw']['stars_rem_total'],
            'II_2gw_stars': g['II']['configs']['2_gw']['stars_rem_total'],
            'I_2gw_pbh_cons': g['I']['configs']['2_gw']['pbh_cons_total'],
            'I_2gw_bh_all': g['I']['configs']['2_gw']['bh_all_total'],
            'I_3ssd_stars': g['I']['configs']['3_ssd']['stars_rem_total'],
            'I_3ssd_bh_all': g['I']['configs']['3_ssd']['bh_all_total'],
        })
    write_csv(os.path.join(OUT_DIR, 'mass_sheet_sensitivity.csv'), ms_rows)

    # 5. Non-dilute multi-star field simulations (galaxy & cluster + hybrid PBH+stars + convergence + binary check!)
    print("[6/7] Running exact multi-star embedded field simulations (non-dilute regime)...")
    # Check posterior clamp margin with max_imgs=1024; re-run only polished outputs here via patch script if needed
    # (run_all.py already passes default max_imgs=1024 from stellar_field.py)
    sf_rows = []
    # Galaxy stellar field (kappa_*=0.15, Chabrier + 20% remnants up to 27 Msun)
    for br in ('I', 'II'):
        for mu_m in [3.0, 5.0, 10.0, 20.0, 50.0, 100.0]:
            r = sf.simulate_stellar_field(
                mu_m, br, 0.15, n_real=150, mass_mode='chabrier_rem', m_bh_max=27.0,
                z_L=0.5, grid_n=120, r_pad_sigma=4.0, max_stars=3000, seed=1000 + int(mu_m)
            )
            sf_rows.append(dict(label=f'gal_k0.15_{br}', **r))
    # Dedicated GW231123-peak redshift check at mu=100, <z_L>=1.274 (corresponding to z_S=4.28), n_real=300
    r_peak = sf.simulate_stellar_field(
        100.0, 'I', 0.15, n_real=300, mass_mode='chabrier_rem', m_bh_max=27.0,
        z_L=1.274, grid_n=120, r_pad_sigma=4.0, max_stars=3000, seed=1127
    )
    sf_rows.append(dict(label='gal_k0.15_I_zL1p27', **r_peak))
    # Cluster stellar field (kappa_*=0.01)
    for mu_m in [10.0, 30.0, 100.0, 300.0]:
        r = sf.simulate_stellar_field(
            mu_m, 'I', 0.01, n_real=150, mass_mode='chabrier_rem', m_bh_max=27.0,
            z_L=0.5, grid_n=120, r_pad_sigma=4.0, max_stars=3000, seed=2000 + int(mu_m)
        )
        sf_rows.append(dict(label='cl_k0.01_I', **r))
    # Heavy-remnant galaxy check (m_bh_max=80 Msun) & 10 Msun dense clump (Goyal+2026 App E analog!)
    for mu_m in [20.0, 50.0]:
        r = sf.simulate_stellar_field(
            mu_m, 'I', 0.15, n_real=120, mass_mode='chabrier_rem', m_bh_max=80.0,
            z_L=0.5, grid_n=120, r_pad_sigma=4.0, max_stars=3000, seed=3000 + int(mu_m)
        )
        sf_rows.append(dict(label='gal_k0.15_mBH80_I', **r))
    for mu_m in [10.0, 30.0]:
        r = sf.simulate_stellar_field(
            mu_m, 'I', 0.15, n_real=100, mass_mode='mono', m_mono=10.0,
            z_L=0.5, grid_n=120, r_pad_sigma=4.0, max_stars=2000, seed=4000 + int(mu_m)
        )
        sf_rows.append(dict(label='gal_mono10Msun_I', **r))
    # Hybrid galaxy stars (k*=0.15) + PBHs (M=30 Msun, k_pbh=0.00035 -> f_PBH~1e-3; and M=100, k_pbh=0.0001 -> f~3e-4)
    for m_p, f_p in [(30.0, 1e-3), (100.0, 3e-4), (30.0, 1e-2)]:
        k_p = 0.35 * f_p
        r = sf.simulate_stellar_field(
            30.0, 'I', 0.15, n_real=120, mass_mode='chabrier_rem', m_bh_max=27.0,
            z_L=0.5, grid_n=120, r_pad_sigma=4.0, max_stars=3000,
            kappa_pbh=k_p, m_pbh=m_p, seed=5000 + int(m_p) + int(1e4 * f_p)
        )
        sf_rows.append(dict(label=f'hybrid_M{int(m_p)}_f{f_p:.0e}_I', **r))
    write_csv(os.path.join(OUT_DIR, 'stellar_field_results.csv'), sf_rows)

    # Stellar field convergence table (grid_n, r_pad_sigma, n_real — including finer run!)
    sf_conv_rows = []
    for gn, rpad, nreal in [(80, 3.0, 100), (120, 4.0, 150), (180, 5.0, 200), (220, 6.0, 250)]:
        r = sf.simulate_stellar_field(
            10.0, 'I', 0.15, n_real=nreal, mass_mode='chabrier_rem', m_bh_max=27.0,
            z_L=0.5, grid_n=gn, r_pad_sigma=rpad, max_stars=4000, seed=9000 + gn
        )
        sf_conv_rows.append(r)
    write_csv(os.path.join(OUT_DIR, 'stellar_field_convergence.csv'), sf_conv_rows)

    # Embedded binary N=2 check across mu_macro
    bin_res = {}
    for mu_m in [5.0, 10.0, 30.0, 100.0]:
        bin_res[f'I_mu{int(mu_m)}'] = sf.check_embedded_binary(mu_m, 'I', q_m=0.3, n_real=1500, seed=700 + int(mu_m))
        bin_res[f'II_mu{int(mu_m)}'] = sf.check_embedded_binary(mu_m, 'II', q_m=0.3, n_real=1500, seed=800 + int(mu_m))
    with open(os.path.join(OUT_DIR, 'embedded_binary_check.json'), 'w') as fp:
        json.dump(bin_res, fp, indent=2)

    # 6. Summary JSON + publication-quality figures
    print("[7/7] Writing summary.json and generating figures...")
    summary = {
        'elapsed_s': round(time.time() - t0, 2),
        'population': {
            'lam0': pop.lam0, 'lam1': pop.lam1, 'alpha1': pop.alpha1, 'alpha2': pop.alpha2,
            'm_break': pop.m_break, 'm_high': pop.m_high, 'beta_q': pop.beta_q,
            'frac_m1_8_15': pop.frac_m1_range(8, 15),
            'imbh_frac_100_200': pop.imbh_fraction(),
            'R_z0p2_gpc3_yr': float(pop.R_z_gpc3_yr(0.2)),
        },
        'detector_O4low': {
            'bns_range_mpc': det_lo.bns_range_mpc(),
            'R_U_det_yr': main_res['R_U_det_yr'],
            'R_SL_gal_I_yr': main_res['environments']['galaxy']['R_SL_det_yr']['I'],
            'R_SL_gal_II_yr': main_res['environments']['galaxy']['R_SL_det_yr']['II'],
            'R_SL_cl_I_yr': main_res['environments']['cluster']['R_SL_det_yr']['I'],
            'R_SL_cl_II_yr': main_res['environments']['cluster']['R_SL_det_yr']['II'],
        },
        'detector_O4high': {
            'bns_range_mpc': det_hi.bns_range_mpc(),
            'R_U_det_yr': o4h_res['R_U_det_yr'],
            'R_SL_gal_I_yr': o4h_res['environments']['galaxy']['R_SL_det_yr']['I'],
            'R_SL_gal_II_yr': o4h_res['environments']['galaxy']['R_SL_det_yr']['II'],
        },
        'isolated_benchmarks_2607_21834': iso_bm,
        'event_prior_odds': {
            env: main_res['environments'][env]['event_prior_odds'] for env in ('galaxy', 'cluster')
        },
        'event_prior_odds_controlled_dilute': {
            env: main_res['environments'][env]['event_prior_odds_ctrl'] for env in ('galaxy', 'cluster')
        },
        'P_cond_SL_det': {
            env: main_res['environments'][env]['P_cond_SL_det'] for env in ('galaxy', 'cluster')
        },
        'gw231123_marginal_prior_odds': {
            env: {
                br: {
                    'mu_cut_controlled_dilute': main_res['environments'][env]['gw231123'][br]['mu_cut_controlled_dilute'],
                    'Pi_SL_only_total': main_res['environments'][env]['gw231123'][br]['Pi_SL_only_total'],
                    'Pi_SL_only_ctrl': main_res['environments'][env]['gw231123'][br]['Pi_SL_only_ctrl'],
                    'configs': {
                        cfg: {k: v for k, v in vals.items() if not isinstance(v, list)}
                        for cfg, vals in main_res['environments'][env]['gw231123'][br]['configs'].items()
                    }
                }
                for br in ('I', 'II')
            }
            for env in ('galaxy', 'cluster')
        },
        'three_image_r1_thresholds': r1_thresholds,
        'three_image_box_sensitivity': box_sens_rows,
        'embedded_binary_check': bin_res,
    }
    with open(os.path.join(OUT_DIR, 'summary.json'), 'w') as fp:
        json.dump(summary, fp, indent=2)

    # Figures
    _make_figures(cond_gal, cond_cl, main_res, sf_rows, asymp_rows)
    print(f"Done in {time.time() - t0:.1f}s! Summary saved to {OUT_DIR}/summary.json")


def _make_figures(cond_gal, cond_cl, main_res, sf_rows, asymp_rows):
    # Fig 1: Formal dilute-limit conditional probability P(C | SL, mu_macro) vs mu_macro
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    for ax, cond, title, mu_cut in [
        (axes[0], cond_gal, r'Galaxy SIS ($\kappa_* = 0.15$; controlled $\mu \leq 6.7$)', 1.0 / 0.15),
        (axes[1], cond_cl, r'Cluster NFW ($\kappa_* = 0.01$; controlled $\mu \leq 100$)', 100.0),
    ]:
        mu_I = [r['mu_macro'] for r in cond['I']]
        ax.axvspan(mu_cut, 1000.0, color='0.90', alpha=0.65, label=r'Extrapolated ($\kappa_*|\mu|>1$)')
        ax.axvline(mu_cut, color='0.35', ls='--', lw=1.2)
        ax.loglog(mu_I, [max(r['star_p_2_broad'], 1e-12) for r in cond['I']], '-', lw=2, label=r'Stars+rem, 2-img broad (Type I)')
        ax.loglog(mu_I, [max(r['star_p_2_gw'], 1e-12) for r in cond['I']], '--', lw=2, label=r'Stars+rem, 2-img GW231123 (I)')
        ax.loglog(mu_I, [max(r['star_p_2_gw'], 1e-12) for r in cond['II']], ':', lw=2, label=r'Stars+rem, 2-img GW231123 (II)')
        ax.loglog(mu_I, [max(r['pbh_cons_p_2_gw'], 1e-12) for r in cond['I']], '-.', lw=1.8, label=r'PBH ($f_{\rm PBH}$ cons, opt $M$, I)')
        ax.loglog(mu_I, [max(r['bh_all_p_2_gw'], 1e-12) for r in cond['I']], '-', lw=1.5, alpha=0.85, label=r'BH ($f_{\rm BH}$ all, opt $M$, I)')
        ax.loglog(mu_I, [max(r['imbh_gc_p_2_gw'], 1e-12) for r in cond['I']], '--', lw=1.3, alpha=0.8, label=r'IMBH-GC ($f=2\times10^{-7}$, I)')
        ax.loglog(mu_I, [max(r['star_p_3_ssd'], 1e-12) for r in cond['I']], '-', lw=1.2, color='k', alpha=0.75, label=r'Stars+rem, 3-img SSD any $r$ (I)')
        ax.set_xlabel(r'$|\mu_{\rm macro}|$')
        ax.set_title(title)
        ax.set_ylim(1e-10, 2.0)
        ax.set_xlim(2.0, 1000.0)
        ax.grid(True, which='both', alpha=0.25)
    axes[0].set_ylabel(r'Formal dilute-limit $P(\mathcal{C}\mid{\rm SL}, \mu_{\rm macro})$')
    axes[1].legend(fontsize=7.2, loc='lower right')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig1_conditional_vs_mu.png'), dpi=160)
    plt.close(fig)

    # Fig 2: Differential GW231123 formal dilute-limit integrand d(Pi)/d(log10 mu_macro)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6), sharey=True)
    for ax, env, title, mu_cut in [
        (axes[0], 'galaxy', r'Galaxy macro-lens ($\kappa_* = 0.15$; controlled $\mu \leq 6.7$)', 1.0 / 0.15),
        (axes[1], 'cluster', r'Cluster macro-lens ($\kappa_* = 0.01$; controlled $\mu \leq 100$)', 100.0),
    ]:
        gI = main_res['environments'][env]['gw231123']['I']
        gII = main_res['environments'][env]['gw231123']['II']
        mu = np.array(gI['mu_grid'])
        ax.axvspan(mu_cut, 1000.0, color='0.90', alpha=0.65, label=r'Extrapolated ($\kappa_*|\mu|>1$)')
        ax.axvline(mu_cut, color='0.35', ls='--', lw=1.2)
        ax.loglog(mu, np.maximum(gI['Pi_SL_only_dlog10mu'], 1e-20), 'k--', lw=1.5, label='Macro SL only (no micro req.)')
        ax.loglog(mu, np.maximum(gI['configs']['2_gw']['stars_rem_dlog10mu'], 1e-20), '-', lw=2, label='Stars+rem, 2-img GW231123 (I)')
        ax.loglog(mu, np.maximum(gII['configs']['2_gw']['stars_rem_dlog10mu'], 1e-20), ':', lw=2, label='Stars+rem, 2-img GW231123 (II)')
        ax.loglog(mu, np.maximum(gI['configs']['2_gw']['pbh_strict_dlog10mu'], 1e-20), '-.', lw=1.8, label=r'PBH strict, 2-img GW231123 (I)')
        ax.loglog(mu, np.maximum(gI['configs']['2_gw']['bh_all_dlog10mu'], 1e-20), '-', lw=1.6, alpha=0.85, label=r'BH all, 2-img GW231123 (I)')
        ax.set_xlabel(r'$|\mu_{\rm macro}|$')
        ax.set_title(title)
        ax.set_ylim(1e-12, 1e1)
        ax.set_xlim(2.0, 1000.0)
        ax.grid(True, which='both', alpha=0.25)
    axes[0].set_ylabel(r'Formal dilute ${\rm d}\Pi_{\rm GW231123} / {\rm d}\log_{10}\mu_{\rm macro}$')
    axes[1].legend(fontsize=7.2, loc='best')
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig2_gw231123_prior_odds_vs_mu.png'), dpi=160)
    plt.close(fig)

    # Fig 3: Multi-star time-delay spread & Chang-Refsdal 3-image box sensitivity
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))
    for lbl, ls, mk in [('gal_k0.15_I', '-', 'o'), ('gal_k0.15_II', '--', 's'),
                        ('cl_k0.01_I', '-.', '^'), ('gal_k0.15_mBH80_I', ':', 'D')]:
        sub = [r for r in sf_rows if r['label'] == lbl]
        if sub:
            mu = [r['mu_macro'] for r in sub]
            q50 = [r['dt_spread_q50_ms'] for r in sub]
            q95 = [r['dt_spread_q95_ms'] for r in sub]
            axes[0].loglog(mu, np.maximum(q50, 1e-3), ls, marker=mk, lw=1.8, label=f'{lbl} (med)')
            axes[0].loglog(mu, np.maximum(q95, 1e-3), ls, alpha=0.45, lw=1.1)
    sub_pk = [r for r in sf_rows if r['label'] == 'gal_k0.15_I_zL1p27']
    if sub_pk:
        rpk = sub_pk[0]
        axes[0].loglog([rpk['mu_macro']], [rpk['dt_spread_q50_ms']], '*', color='C3', ms=10, zorder=5,
                       label=r'gal_I ($z_L=1.274$, med / 95th)')
        axes[0].loglog([rpk['mu_macro']], [rpk['dt_spread_q95_ms']], '*', color='C3', ms=8, mfc='none', zorder=5)
    axes[0].axhspan(15.0, 28.0, color='gray', alpha=0.2, label=r'GW231123 $\Delta t_{21}$ (90% CI)')
    axes[0].set_xlabel(r'$|\mu_{\rm macro}|$')
    axes[0].set_ylabel(r'Bright-image time spread $\Delta t_{\rm spread}$ [ms]')
    axes[0].set_title('Multi-star field time spread (thin = 95th pct)')
    axes[0].legend(fontsize=7.2)
    axes[0].grid(True, which='both', alpha=0.25)

    abs_v = [r['a_over_b'] for r in asymp_rows]
    axes[1].semilogx(abs_v, [r['max_r_NRSur90'] for r in asymp_rows], 'o-', lw=2, label='Exact box [0.12,0.49]x[0.01,0.09]')
    axes[1].semilogx(abs_v, [r['max_r_mu21_0p495'] for r in asymp_rows], '^-', lw=1.6, label=r'+0.005 edge [0.12,0.495]x[0.01,0.09]')
    axes[1].semilogx(abs_v, [r['max_r_relaxed'] for r in asymp_rows], 's--', lw=1.8, label='Relaxed [0.10,0.52]x[0.005,0.10]')
    axes[1].axhline(1.0, color='0.35', ls='-', lw=0.9, alpha=0.8)
    axes[1].axhspan(1.0, 3.0, color='C3', alpha=0.15, label=r'GW231123 $\Delta t_{32}/\Delta t_{21}$ range')
    axes[1].axhline(1.73, color='C3', ls=':', lw=1.5, label='NRSur median ratio 1.73')
    axes[1].annotate('Exact corner: 0.998\n+0.005 edge: 1.020',
                     xy=(0.01332, 1.00), xytext=(0.0014, 0.50),
                     fontsize=7.5, arrowprops=dict(arrowstyle='->', color='0.3', lw=0.9),
                     bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='0.7', alpha=0.9))
    axes[1].set_xlabel(r'$a/b = (1-\tilde{\gamma})/(1+\tilde{\gamma}) \simeq \mu_{\rm macro}^{-1}$')
    axes[1].set_ylabel(r'$\max\,(\Delta t_{32}/\Delta t_{21})$ (Type I, SSD)')
    axes[1].set_title('Single embedded point mass 3-image box sensitivity')
    axes[1].legend(fontsize=7.0, loc='upper right')
    axes[1].grid(True, which='both', alpha=0.25)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, 'fig3_stellar_field_and_3img.png'), dpi=160)
    plt.close(fig)


if __name__ == '__main__':
    main()
