"""
prepare_desi_data.py — Self-contained empirical GD-1 radial-velocity dispersion
posterior generator from the bundled DESI DR2 679-star catalog (Jarvis+26,
arXiv:2604.20958, Zenodo 23599156) and Nibauer+26 (arXiv:2510.02247) benchmark.

Quantifies non-circular, velocity-blind astrometric cocoon contamination inside the
thin-stream spatial aperture (|DELTA_PHI2| < 0.75 deg) and writes exact marginalized
1D posteriors P(sigma_vr | D) in Nibauer+26's 3 bins [-60,-40], [-40,-20], [-20,0]
to data/obs_posteriors.npz and data/desi_audit.json.

Run with:
  python3 prepare_desi_data.py
"""
import os
import json
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
CSV_PATH = os.path.join(DATA_DIR, 'desi_dr2_gd1.csv')
OUT_NPZ = os.path.join(DATA_DIR, 'obs_posteriors.npz')
OUT_JSON = os.path.join(DATA_DIR, 'desi_audit.json')

BINS = [(-60.0, -40.0), (-40.0, -20.0), (-20.0, 0.0)]
SGRID = np.linspace(0.02, 15.0, 1500)


# Digitized Nibauer+26 (arXiv:2510.02247) Fig. 10 (top panel, |Delta v_r| < 30 km/s)
# 1D marginal posterior histograms P(sigma_{Delta v_r} | D), extracted directly from the
# published vector PDF (raw_area = 1.0000 in all three bins; medians 1.68, 4.76, 3.68 km/s;
# the leftmost bin edge of the digitized 15-bin middle-bin histogram lies at 1.604 km/s).
FIG10_HIST = [
    (
        np.array([0.000, 0.498, 0.995, 1.493, 1.991, 2.489, 2.986, 3.484,
                  3.982, 4.479, 4.977, 5.475, 5.973, 6.470, 6.968, 7.466]),
        np.array([0.2967, 0.3094, 0.2927, 0.2954, 0.2759, 0.2317, 0.1581, 0.0757,
                  0.0429, 0.0214, 0.0067, 0.0007, 0.0007, 0.0007, 0.0007]),
    ),
    (
        np.array([1.604, 1.983, 2.362, 2.741, 3.120, 3.499, 3.878, 4.257,
                  4.636, 5.014, 5.393, 5.772, 6.151, 6.530, 6.909, 7.288]),
        np.array([0.0246, 0.0405, 0.0695, 0.0977, 0.1126, 0.1936, 0.2507, 0.3722,
                  0.4672, 0.4522, 0.2859, 0.1522, 0.0862, 0.0264, 0.0079]),
    ),
    (
        np.array([0.003, 0.565, 1.127, 1.688, 2.250, 2.812, 3.374, 3.936,
                  4.498, 5.060, 5.622, 6.183, 6.745, 7.307, 7.869, 8.431]),
        np.array([0.1098, 0.0546, 0.0890, 0.1026, 0.1554, 0.2237, 0.2800, 0.2996,
                  0.2450, 0.1299, 0.0659, 0.0172, 0.0053, 0.0012, 0.0006]),
    ),
]


def hist_pdf(x, edges, heights):
    p = np.zeros_like(x, dtype=np.float64)
    for j in range(len(heights)):
        p[(x >= edges[j]) & (x < edges[j + 1])] = heights[j]
    return p / max(np.trapezoid(p, x), 1e-30)


def split_normal_pdf(x, mu, sig_lo, sig_hi):
    s = np.where(x < mu, sig_lo, sig_hi)
    p = np.exp(-0.5 * ((x - mu) / s) ** 2)
    p = np.where(x >= 0.0, p, 0.0)
    return p / max(np.trapezoid(p, x), 1e-30)


def total_dispersion_posterior(dv, verr, sgrid):
    """
    Exact heteroscedastic Gaussian likelihood for total dispersion sigma_tot (intrinsic + binary),
    marginalizing analytically over the mean velocity offset mu_b in each bin with flat prior:
      p(sigma_tot | {dv_i, verr_i}) propto [sum_i w_i]^{-1/2} * prod_i w_i^{1/2} * exp(-0.5 sum_i w_i (dv_i - mu_hat)^2)
      where w_i = 1 / (sigma_tot^2 + verr_i^2).
    """
    dv = np.asarray(dv, dtype=np.float64)
    ve2 = np.asarray(verr, dtype=np.float64) ** 2
    s2 = sgrid[:, None] ** 2  # (G, 1)
    var = s2 + ve2[None, :]   # (G, N)
    w = 1.0 / var
    wsum = np.sum(w, axis=1)
    mu_hat = np.sum(w * dv[None, :], axis=1) / wsum
    chi2 = np.sum(w * (dv[None, :] - mu_hat[:, None]) ** 2, axis=1)
    logp = -0.5 * np.sum(np.log(var), axis=1) - 0.5 * np.log(wsum) - 0.5 * chi2
    logp -= np.max(logp)
    p = np.exp(logp)
    return p / max(np.trapezoid(p, sgrid), 1e-30)


def marginalize_binary_dispersion(p_tot, sgrid, mu_bin=2.6, slo_bin=1.4, shi_bin=1.2):
    """
    Marginalize P(sigma_tot | D) over Nibauer+26 Sec. II binary velocity dispersion
    posterior sigma_bin = 2.6 (+1.2 / -1.4) km/s via exact quadrature:
      P(sigma_int | D) propto int P(sigma_tot = sqrt(sigma_int^2 + sigma_bin^2) | D) * (sigma_int / sigma_tot) * P(sigma_bin) d sigma_bin
    Wait: with flat prior on sigma_int >= 0, P(D | sigma_int, sigma_bin) = L(sigma_tot = sqrt(sigma_int^2 + sigma_bin^2)),
    so P(sigma_int | D) propto int L(sqrt(sigma_int^2 + sigma_bin^2)) * P(sigma_bin) d sigma_bin (no extra Jacobian factor!).
    """
    bgrid = np.linspace(0.0, 8.0, 400)
    p_bin = split_normal_pdf(bgrid, mu_bin, slo_bin, shi_bin)
    stot_mat = np.sqrt(sgrid[:, None] ** 2 + bgrid[None, :] ** 2)
    l_mat = np.interp(stot_mat, sgrid, p_tot, left=0.0, right=0.0)
    p_int = np.trapezoid(l_mat * p_bin[None, :], bgrid, axis=1)
    return p_int / max(np.trapezoid(p_int, sgrid), 1e-30)


def posterior_summary(sgrid, p):
    cdf = np.cumsum(p)
    cdf = (cdf - cdf[0]) / max(cdf[-1] - cdf[0], 1e-30)
    q05, q16, q50, q84, q95 = np.interp([0.05, 0.16, 0.50, 0.84, 0.95], cdf, sgrid)
    return {
        'q05': round(float(q05), 3), 'q16': round(float(q16), 3), 'q50': round(float(q50), 3),
        'q84': round(float(q84), 3), 'q95': round(float(q95), 3),
        'err_lo': round(float(q50 - q16), 3), 'err_hi': round(float(q84 - q50), 3),
    }


def main():
    df = pd.read_csv(CSV_PATH)
    p_mem = df['P_THIN'].values + df['P_COCOON'].values
    phi1 = df['phi1'].values
    dp2 = df['DELTA_PHI2'].values
    dv = df['DELTA_VGSR'].values
    verr = df['V_ERR'].values
    dpm1 = df['DELTA_PM_PHI1'].values
    dpm2 = df['DELTA_PM_PHI2'].values
    pm1_err = df['PM_PHI1_ERR'].values
    pm2_err = df['PM_PHI2_ERR'].values
    p_coc = df['P_COCOON'].values

    # Digitized Nibauer+26 Fig. 10 marginal posterior histograms (leftmost Bin 1 histogram
    # edge at 1.604 km/s; see run_review_diagnostics.py for nonzero-tail sensitivity below 1.604 km/s)
    D0_fig10 = np.vstack([hist_pdf(SGRID, edges, heights) for edges, heights in FIG10_HIST])

    # Legacy split-normal approximation (1.7+-1.2, 4.8+0.7/-1.2, 3.7+1.2/-1.8) retained for
    # explicit before/after static-control ablation (nonzero tail below 1.604 km/s & medians shifted -0.3 km/s).
    D0 = np.vstack([
        split_normal_pdf(SGRID, 1.7, 1.2, 1.2),
        split_normal_pdf(SGRID, 4.8, 1.2, 0.7),
        split_normal_pdf(SGRID, 3.7, 1.8, 1.2),
    ])

    # Velocity-blind astrometric selections on homogeneous DESI DR2 (Jarvis+26, |dv| < 30 km/s)
    m_base = (p_mem > 0.5) & (np.abs(dp2) < 0.75) & (np.abs(dv) < 30.0)
    # D1_ap: Nibauer+26-equivalent spatial thin aperture (no PM cocoon cut)
    m_D1 = m_base
    # D2_pm1: 100% velocity-blind astrometric cocoon filter removing Jarvis+26 Sec. V.2 foreground PM cloud
    m_D2 = m_base & (np.abs(dpm1) < 1.0)
    # D3_pm2d: tighter velocity-blind 2D proper-motion core (chi2_pm < 4 using 0.25 mas/yr intrinsic thin-stream PM floor)
    chi2_pm = (dpm1 / np.hypot(pm1_err, 0.25)) ** 2 + (dpm2 / np.hypot(pm2_err, 0.15)) ** 2
    m_D3 = m_base & (chi2_pm < 4.0)

    out_npz = {'sgrid': SGRID, 'D0_fig10': D0_fig10, 'D0_nib26': D0}
    audit = {
        'D0_fig10': [posterior_summary(SGRID, D0_fig10[b]) for b in range(3)],
        'D0_nib26': [posterior_summary(SGRID, D0[b]) for b in range(3)],
        'cuts': {},
    }

    for name, mask in [('D1_ap', m_D1), ('D2_pm1', m_D2), ('D3_pm2d', m_D3)]:
        p_int_3 = np.empty((3, len(SGRID)))
        p_nob_3 = np.empty((3, len(SGRID)))
        bin_info = []
        for b, (lo, hi) in enumerate(BINS):
            mb = mask & (phi1 >= lo) & (phi1 < hi)
            n_b = int(np.sum(mb))
            f_coc = float(np.mean(p_coc[mb] > 0.5)) if n_b > 0 else 0.0
            n_out10 = int(np.sum(np.abs(dv[mb]) > 10.0))
            p_tot = total_dispersion_posterior(dv[mb], verr[mb], SGRID)
            p_int = marginalize_binary_dispersion(p_tot, SGRID)
            p_nob_3[b] = p_tot
            p_int_3[b] = p_int
            bin_info.append({
                'phi1_bin': [lo, hi],
                'N_stars': n_b,
                'cocoon_frac_pcoc_gt_0p5': round(f_coc, 4),
                'N_abs_dv_gt_10': n_out10,
                'raw_std_dv': round(float(np.std(dv[mb], ddof=1)), 3),
                'posterior_with_bin': posterior_summary(SGRID, p_int),
                'posterior_nobin': posterior_summary(SGRID, p_tot),
            })
        out_npz[name] = p_int_3
        out_npz[name + '_nobin'] = p_nob_3
        audit['cuts'][name] = {
            'N_total_in_3bins': int(sum(x['N_stars'] for x in bin_info)),
            'bins': bin_info,
        }

    # Check velocity-blindness: how many |dv|>10 stars are caught by |dpm1|>=1.0 vs total removed
    rem_mid = m_D1 & (~m_D2) & (phi1 >= -40.0) & (phi1 < -20.0)
    all_mid = m_D1 & (phi1 >= -40.0) & (phi1 < -20.0)
    audit['velocity_blind_filter_mid_bin'] = {
        'N_before': int(np.sum(all_mid)),
        'N_removed_by_dpm1_ge_1': int(np.sum(rem_mid)),
        'N_outliers_dv_gt_10_before': int(np.sum(np.abs(dv[all_mid]) > 10.0)),
        'N_outliers_dv_gt_10_removed': int(np.sum(np.abs(dv[rem_mid]) > 10.0)),
        'mean_pcoc_of_removed': round(float(np.mean(p_coc[rem_mid])), 4),
    }

    np.savez(OUT_NPZ, **out_npz)
    with open(OUT_JSON, 'w') as f:
        json.dump(audit, f, indent=2)

    print("=== DESI DR2 GD-1 Empirical Audit & Posteriors Generated ===")
    for name in ['D1_ap', 'D2_pm1', 'D3_pm2d']:
        bs = audit['cuts'][name]['bins']
        s_str = [f"{x['posterior_with_bin']['q50']:.2f}(+{x['posterior_with_bin']['err_hi']:.2f}/-{x['posterior_with_bin']['err_lo']:.2f})" for x in bs]
        c_str = [f"{x['cocoon_frac_pcoc_gt_0p5']*100:.1f}%" for x in bs]
        print(f"  {name:8s} (N={audit['cuts'][name]['N_total_in_3bins']:3d}): sig_vr={s_str} | coc_frac={c_str}")
    print(f"  Mid-bin |dpm1|>=1.0 removes {audit['velocity_blind_filter_mid_bin']['N_removed_by_dpm1_ge_1']} stars "
          f"(catching {audit['velocity_blind_filter_mid_bin']['N_outliers_dv_gt_10_removed']}/"
          f"{audit['velocity_blind_filter_mid_bin']['N_outliers_dv_gt_10_before']} |dv|>10 km/s outliers; "
          f"mean P_coc={audit['velocity_blind_filter_mid_bin']['mean_pcoc_of_removed']:.3f}).")


if __name__ == '__main__':
    main()
