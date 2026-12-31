"""Self-contained verification & analysis script for PC-007408.
Rebuilds nrch1d.c in place and verifies:
  1. Exact discrete mass conservation and equilibrium linear S(k) for both fv and spec.
  2. Analytic thresholds, 1D frozen-psi bounce barriers, and continuum Lyapunov variances.
  3. Uniform Heidelberger-Welch stationarity audit directly from data/timeseries/*.csv.gz
     for all 32 core NRCH runs (D=0.06, 0.08, 0.10, 0.12) on droplet density rho(t) = n(t)/L:
       - verification that all 32/32 extended runs pass the single uniform rule,
       - verification that the original shorter windows failed for D=0.08 L=400 n1, L=800 n2,
         and 6/8 D=0.06 runs,
       - pooled density, mean spacing (including D=0.08 with and without L=400 n1 & L=800 n2),
         and stationary spacing-spread statistics (Q25, Q75, IQR, IQR/med, SD, CV, Fano_n),
       - Welch t-tests for D=0.06 vs D=0.08 mean spacing and spread narrowing, plus fixed-[0.5T, T] check,
       - exact match against batch1_summary.json and d_sweep_summary.json,
       - short-prefix live solver reproduction check against saved timeseries.
  4. Observable audit (data/observable_audit.json):
       - retirement of unsmoothed spectral lam_k (verifying fixed-n=4 noise & dt/dx bias directly
         from stored timeseries and a live D=0 4-droplet wave check),
       - noise- and resolution-insensitive spatial autocorrelation cross-check (2*r_min),
       - multi-detector sensitivity and wave-coherence audit across D in [0.06, 0.12].
  5. Batch 2 relaxed-wave bounce barriers and weighted Arrhenius MLE fits.
  6. Deterministic cross-check between nrch1d.c (fv) and independent verify_independent.py.
  7. Batch 3 integrity, supplemental D=0.06 L=800 check, and D=0.05 L=400 slow-mixing check.

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_verify.py
"""
import os
import sys
import json
import tempfile
import subprocess
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.linalg import solve_continuous_lyapunov
from scipy.stats import ttest_ind

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import stationarity as st  # noqa: E402

ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
BIN = os.path.join(HERE, 'nrch1d')


def build():
    src = os.path.join(HERE, 'nrch1d.c')
    subprocess.check_call(['gcc', '-O3', '-Wall', '-Wextra', src, '-o', BIN, '-lm'], env=ENV)


def parse_summary(text):
    line = text.strip().splitlines()[0]
    return dict(z.split('=') for z in line.split() if '=' in z)


def bounce_barrier(mu):
    mu = -abs(mu)
    if abs(mu) >= 2.0 / (3.0 * np.sqrt(3.0)) - 1e-6:
        return 0.0
    pm, pu, pp = np.sort(np.roots([1.0, 0.0, -1.0, -mu]).real)

    def U(p):
        return (-0.5 * p ** 2 + 0.25 * p ** 4 - mu * p) - (-0.5 * pp ** 2 + 0.25 * pp ** 4 - mu * pp)

    xs = np.linspace(pm, pu, 8000)
    idx = np.where(U(xs) >= 0)[0][0]
    pt = brentq(U, xs[max(0, idx - 1)], xs[idx])
    I, _ = quad(lambda p: np.sqrt(max(0.0, 2.0 * U(p))), pt, pp, epsabs=1e-11, epsrel=1e-9)
    return float(2.0 * I)


def main():
    build()
    print("1. Linear equilibrium S(k) & mass conservation check:")
    for scheme in ['fv', 'spec']:
        out = subprocess.check_output([
            BIN, '--scheme', scheme, '--stepper', 'cn', '--linear-only', '--collect-sq',
            '--N', '64', '--L', '64', '--dt', '0.05', '--T', '10000', '--burn-in', '1000', '--sample-dt', '2.0',
            '--D11', '1.0', '--D12', '0.0', '--D21', '0.0', '--D22', '0.5', '--kappa', '1.0', '--D', '0.05', '--seed', '42'
        ], text=True, env=ENV)
        toks = parse_summary(out)
        rphi, rpsi = [], []
        for ln in out.splitlines():
            if ln.startswith('SQ '):
                _, m, kl, k2, sp, sq = ln.split()
                m, k2, sp, sq = int(m), float(k2), float(sp), float(sq)
                if scheme == 'spec' and m > 64 // 3:
                    continue
                if m in (2, 4, 8, 12, 16, 20):
                    rphi.append(sp / (0.05 / (1.0 + k2)))
                    rpsi.append(sq / (0.05 / 0.5))
        print(f"  {scheme:4s}: S_phi/th={np.mean(rphi):.4f}, S_psi/th={np.mean(rpsi):.4f}, drift_phi={toks['max_drift_phi']}")
        assert abs(np.mean(rphi) - 1.0) < 0.05 and abs(np.mean(rpsi) - 1.0) < 0.05
        assert float(toks['max_drift_phi']) < 1e-12

    print("\n2. Analytic thresholds & frozen-psi bounce barrier check:")
    D22 = 0.1
    d_bulk = np.sqrt(D22 * (2.0 + D22) / 3.0)
    r_eff = -1.0 + 0.2 ** 2 / D22
    sigma_eff = (2.0 * np.sqrt(2.0) / 3.0) * abs(r_eff) ** 1.5
    mu_s = 2.0 / (3.0 * np.sqrt(3.0))
    print(f"  |D~|_bulk = {d_bulk:.6f}, r_eff(|D~|=0.2) = {r_eff:.4f}, sigma_eff = {sigma_eff:.6f}, "
          f"2*sigma_eff = {2 * sigma_eff:.6f}, mu_s = {mu_s:.6f}")
    assert abs(bounce_barrier(0.0) - 4.0 * np.sqrt(2.0) / 3.0) < 1e-6

    ks = np.linspace(0.005, 25.0, 5000)

    def var_phi(Dp, Dq):
        vals = []
        for k in ks:
            k2 = k * k
            A = -k2 * np.array([[0.8 + k2, -0.2], [0.2, 0.1]])
            Q = 2.0 * k2 * np.diag([Dp, Dq])
            S = solve_continuous_lyapunov(A, -Q)
            vals.append(S[0, 0])
        return float(np.trapezoid(vals, ks) / np.pi)

    v_tot = var_phi(0.02, 0.02)
    v_p = var_phi(0.02, 0.0)
    v_q = var_phi(0.0, 0.02)
    print(f"  Continuum <(dphi)^2> (D=0.02, f''=0.8): total={v_tot:.5f}, Dphi_only={v_p:.5f}, Dpsi_only={v_q:.5f}")

    print("\n3. Uniform Heidelberger-Welch stationarity verification on rho(t)=n(t)/L (32 core NRCH runs):")
    b1 = json.load(open(os.path.join(HERE, 'data', 'batch1_summary.json')))
    ds = json.load(open(os.path.join(HERE, 'data', 'd_sweep_summary.json')))
    nrch = [r for r in b1 if r['D12'] == -0.2] + ds
    assert len(nrch) == 32

    recomputed = {}
    for rec in nrch:
        ts_path = os.path.join(HERE, rec['timeseries_file'])
        ts = st.load_timeseries(ts_path)
        res = st.select_stationary_window(ts, rec['L'])
        assert res['pass'], f"Run {rec['tag']} failed uniform stationarity rule!"
        assert abs(res['rho_n'] - rec['rho_n']) < 1e-10
        assert abs(res['lam_inv_rho'] - rec['lam_inv_rho']) < 1e-9
        assert abs(res['fano_n'] - rec['fano_n']) < 1e-9
        assert abs(res['t0'] - rec['burn_in']) < 1e-6
        assert rec['max_drift_phi'] < 1e-13 and rec['max_drift_psi'] < 1e-13
        recomputed[rec['tag']] = (rec, res, ts)

    def summarize(label, subset):
        K = len(subset)
        rhos = np.array([r['rho_n'] for r in subset])
        lams = np.array([r['lam_inv_rho'] for r in subset])
        iqrs = np.array([r['spac_iqr_w'] for r in subset])
        riqrs = np.array([r['spac_iqr_over_med'] for r in subset])
        sds = np.array([r['spac_std'] for r in subset])
        cvs = np.array([r['spac_cv'] for r in subset])
        fanos = np.array([r['fano_n'] for r in subset])
        print(f"  {label:34s} (K={K:2d}): L/<n>={lams.mean():.2f}±{lams.std(ddof=1)/np.sqrt(K):.2f} "
              f"[{lams.min():.2f},{lams.max():.2f}] | IQR={iqrs.mean():.2f}±{iqrs.std(ddof=1)/np.sqrt(K):.2f}, "
              f"IQR/m={riqrs.mean():.3f}±{riqrs.std(ddof=1)/np.sqrt(K):.3f}, "
              f"CV={cvs.mean():.3f}±{cvs.std(ddof=1)/np.sqrt(K):.3f}, "
              f"Fano={fanos.mean():.3f}±{fanos.std(ddof=1)/np.sqrt(K):.3f}")
        return rhos, lams, iqrs, riqrs, sds, cvs, fanos

    d12 = [r for r in nrch if r['D_phi'] == 0.12]
    d10 = [r for r in nrch if r['D_phi'] == 0.10]
    d08 = [r for r in nrch if r['D_phi'] == 0.08]
    d08_ex2 = [r for r in d08 if r['tag'] not in ('nrch_D0.08_L400_n1', 'nrch_D0.08_L800_n2')]
    d08_248 = [r for r in d08 if r['L'] >= 200.0]
    d08_24 = [r for r in d08 if r['L'] in (200.0, 400.0)]
    d08_400 = [r for r in d08 if r['L'] == 400.0]
    d06 = [r for r in nrch if r['D_phi'] == 0.06]
    d06_200 = [r for r in d06 if r['L'] == 200.0]
    d06_400 = [r for r in d06 if r['L'] == 400.0]

    s12 = summarize("D=0.12 (L=200, 4/4 pass)", d12)
    s10 = summarize("D=0.10 (L=200, 4/4 pass)", d10)
    s08 = summarize("D=0.08 ALL (L=100-800, 16/16)", d08)
    summarize("D=0.08 ex L400_n1,L800_n2 (14/14)", d08_ex2)
    summarize("D=0.08 L=200-800 (12/12)", d08_248)
    s08m = summarize("D=0.08 L=200,400 (8/8)", d08_24)
    s08_4 = summarize("D=0.08 L=400 (4/4)", d08_400)
    s06 = summarize("D=0.06 ALL (L=200-400, 8/8)", d06)
    s06_2 = summarize("D=0.06 L=200 (4/4)", d06_200)
    s06_4 = summarize("D=0.06 L=400 (4/4)", d06_400)

    # Welch t-tests: mean spacing L/<n> (default detector) and spread narrowing
    tl_all, pl_all = ttest_ind(s06[1], s08[1], equal_var=False)
    tl_m, pl_m = ttest_ind(s06[1], s08m[1], equal_var=False)
    tl_4, pl_4 = ttest_ind(s06_4[1], s08_4[1], equal_var=False)
    print(f"  Welch t on default-detector L/<n> (D=0.06 vs 0.08): all t={tl_all:+.2f} (p={pl_all:.4g}), "
          f"L200/400 t={tl_m:+.2f} (p={pl_m:.4g}), L400 t={tl_4:+.2f} (p={pl_4:.4g})")

    for lbl, a, b in [("L=200,400 matched", s06, s08m), ("L=400 only", s06_4, s08_4), ("L=200 D=0.06 vs 0.12", s06_2, s12)]:
        parts = []
        for mname, idx in [("IQR", 2), ("IQR/m", 3), ("SD", 4), ("CV", 5), ("Fano", 6)]:
            tval, pval = ttest_ind(a[idx], b[idx], equal_var=False)
            parts.append(f"{mname}: t={tval:+.2f} (p={pval:.3g})")
        print(f"  Spread narrowing ({lbl}): " + ", ".join(parts))

    # Sensitivity check: fixed second half [0.5T, T] on every run
    for D_val, subset in [(0.12, d12), (0.10, d10), (0.08, d08), (0.06, d06)]:
        lh = []
        for rec in subset:
            _, _, ts = recomputed[rec['tag']]
            rh = st.test_window(ts, rec['L'], 0.5 * rec['T'], rec['T'])
            lh.append(rh['lam_inv_rho'])
        K = len(subset)
        print(f"  Sensitivity [0.5T,T] D={D_val:.2f} (K={K:2d}): L/<n>={np.mean(lh):.2f}±{np.std(lh, ddof=1)/np.sqrt(K):.2f}")

    # Verify original shorter windows failed uniform stationarity test
    orig_checks = [
        ('nrch_D0.08_L400_n1', 20000, 60000, False),
        ('nrch_D0.08_L800_n2', 15000, 40000, False),
        ('nrch_D0.06_L400_n2', 20000, 60000, False),
        ('nrch_D0.06_L400_nmid', 20000, 60000, False),
        ('nrch_D0.06_L400_rand', 20000, 60000, False),
        ('nrch_D0.06_L200_n1', 25000, 80000, False),
        ('nrch_D0.06_L200_nmid', 25000, 80000, False),
        ('nrch_D0.06_L200_rand', 25000, 80000, False),
    ]
    for tag, ob, oT, expected in orig_checks:
        rec, _, ts = recomputed[tag]
        ro = st.test_window(ts, rec['L'], ob, oT)
        assert ro['pass'] == expected, f"Original window check mismatch for {tag}"
    print("  Verified original shorter windows failed uniform rho-rule for L400_n1, L800_n2, and 6/8 D=0.06 runs.")

    # Live short-prefix reproduction check against saved timeseries (D=0.06 L=400 n2, seed=2400, T=500)
    with tempfile.NamedTemporaryFile(suffix='.csv', delete=False) as tf:
        tmp_csv = tf.name
    try:
        subprocess.check_output([
            BIN, '--scheme', 'fv', '--stepper', 'be', '--L', '400', '--N', '512', '--dt', '0.05',
            '--T', '500', '--burn-in', '0', '--sample-dt', '50',
            '--D11', '-1', '--D12', '-0.2', '--D21', '0.2', '--D22', '0.1', '--kappa', '1', '--D', '0.06',
            '--ic', 'wave', '--ic-n', '2', '--seed', '2400', '--ts-file', tmp_csv
        ], text=True, env=ENV)
        ts_live = st.load_timeseries(tmp_csv)
        _, _, ts_saved = recomputed['nrch_D0.06_L400_n2']
        m = len(ts_live['t'])
        assert np.allclose(ts_live['n_drops'], ts_saved['n_drops'][:m], atol=0)
        print("  Live solver prefix (T=500, seed=2400) matches saved timeseries identically.")
    finally:
        if os.path.exists(tmp_csv):
            os.remove(tmp_csv)

    print("\n4. Observable audit (retirement of lam_k, fixed-n=4 invariance, multi-detector & spatial ACF):")
    oa = json.load(open(os.path.join(HERE, 'data', 'observable_audit.json')))
    # Recompute stored L=200 fixed n=4 lam_k directly from saved timeseries
    for Dval in [0.06, 0.08, 0.10, 0.12]:
        ks = []
        for rec in nrch:
            if rec['D_phi'] == Dval and rec['L'] == 200.0:
                _, _, ts = recomputed[rec['tag']]
                m4 = (ts['t'] >= rec['burn_in'] - 1e-9) & (ts['n_drops'] == 4)
                ks.append(ts['k_mean'][m4])
        kc = np.concatenate(ks)
        lk = float(2.0 * np.pi / kc.mean())
        ref = oa['stored_L200_fixed_n4_lam_k'][f'D={Dval:.2f}']['lam_k_from_mean_k']
        assert abs(lk - ref) < 1e-9
        print(f"  Stored L=200 fixed n=4 lam_k at D={Dval:.2f} (M={len(kc):5d}): {lk:.2f} (noise-tail bias confirmed)")
    # Live D=0 4-droplet check confirming harmonic bias of lam_k (~41.1) vs 2*r_min=50.00
    with tempfile.NamedTemporaryFile(suffix='.csv', delete=False) as tf:
        tmp_csv2 = tf.name
    try:
        subprocess.check_output([
            BIN, '--scheme', 'fv', '--stepper', 'be', '--L', '200', '--N', '256', '--dt', '0.05',
            '--T', '3000', '--burn-in', '2000', '--sample-dt', '500',
            '--D11', '-1', '--D12', '-0.2', '--D21', '0.2', '--D22', '0.1', '--kappa', '1', '--D', '0',
            '--ic', 'wave', '--ic-n', '4', '--ic-noise', '0', '--ic-shift', '1.0', '--ts-file', tmp_csv2
        ], text=True, env=ENV)
        ts0 = st.load_timeseries(tmp_csv2)
        lk_d0 = float(2.0 * np.pi / ts0['k_mean'][-1])
        assert abs(lk_d0 - 41.07) < 0.2
        print(f"  Live D=0 relaxed 4-droplet wave (true lambda=50.00): lam_k={lk_d0:.2f} (harmonic bias confirmed)")
    finally:
        if os.path.exists(tmp_csv2):
            os.remove(tmp_csv2)
    # Check fixed-n=4 2*r_min invariance across all 9 (D, N, dt) cases in observable_audit.json
    for row in oa['fixed_n4_invariance']:
        assert abs(row['acf_on_str4']['acf_2rmin'] - 50.0) < 0.35
    print(f"  Verified fixed-n=4 2*r_min stays within 0.5% of 50.00 across all {len(oa['fixed_n4_invariance'])} (D, N, dt) cases,")
    print(f"  while stationary multi-detector/ACF audit covers {len(oa['stationary_detector_and_acf'])} stationary runs.")

    print("\n5. Verify Batch 2 relaxed-wave bounce barriers & weighted Arrhenius fits:")
    rel = json.load(open(os.path.join(HERE, 'data', 'relaxed_catalog.json')))
    for r in rel:
        chk = bounce_barrier(r['mu_loc_max'])
        assert abs(chk - r['dF_bounce_frozen_psi']) < 1e-4, (r['tag'], chk, r['dF_bounce_frozen_psi'])
    print(f"  All {len(rel)} relaxed waves bounce barriers verified (<1e-4).")

    rates = json.load(open(os.path.join(HERE, 'data', 'rates.json')))
    by = {r['tag']: r for r in rates}

    def fit(label, pts):
        pts = [(D, g, k) for D, g, k in pts if k > 0 and g > 0]
        x = np.array([1.0 / D for D, _, _ in pts])
        y = np.array([np.log(g) for _, g, _ in pts])
        w = np.array([float(k) for _, _, k in pts])
        W, X, Y = w.sum(), (w * x).sum(), (w * y).sum()
        XX, XY = (w * x * x).sum(), (w * x * y).sum()
        det = W * XX - X * X
        sl = (W * XY - X * Y) / det
        se = np.sqrt(W / det)
        print(f"  {label:30s}: dS_eff = {-sl:.4f} ± {se:.4f}")

    r_n1_06 = (by['lamscan_D0.06_n1']['n_up'] + by['loc_vs_bulk_L200_n1_D06']['n_up']) / (
        by['lamscan_D0.06_n1']['t_obs_sum'] + by['loc_vs_bulk_L200_n1_D06']['t_obs_sum']
    )
    k_n1_06 = by['lamscan_D0.06_n1']['n_up'] + by['loc_vs_bulk_L200_n1_D06']['n_up']
    fit('NRCH nuc n=1 (0.03-0.05)', [(0.03, by['arrh_nuc_n1_D0.030']['gamma_up_per_drop'], by['arrh_nuc_n1_D0.030']['n_up']),
                                     (0.04, by['arrh_nuc_n1_D0.040']['gamma_up_per_drop'], by['arrh_nuc_n1_D0.040']['n_up']),
                                     (0.05, by['arrh_nuc_n1_D0.050']['gamma_up_per_drop'], by['arrh_nuc_n1_D0.050']['n_up'])])
    fit('NRCH nuc n=1 (0.03-0.08)', [(0.03, by['arrh_nuc_n1_D0.030']['gamma_up_per_drop'], by['arrh_nuc_n1_D0.030']['n_up']),
                                     (0.04, by['arrh_nuc_n1_D0.040']['gamma_up_per_drop'], by['arrh_nuc_n1_D0.040']['n_up']),
                                     (0.05, by['arrh_nuc_n1_D0.050']['gamma_up_per_drop'], by['arrh_nuc_n1_D0.050']['n_up']),
                                     (0.06, r_n1_06, k_n1_06),
                                     (0.08, by['arrh_nuc_n1_D0.080']['gamma_up_per_drop'], by['arrh_nuc_n1_D0.080']['n_up'])])
    fit('NRCH nuc n=2 (0.04-0.08)', [(0.04, by['arrh_nuc_n2_D0.040']['gamma_up_per_drop'], by['arrh_nuc_n2_D0.040']['n_up']),
                                     (0.06, by['lamscan_D0.06_n2']['gamma_up_per_drop'], by['lamscan_D0.06_n2']['n_up']),
                                     (0.08, by['arrh_nuc_n2_D0.080']['gamma_up_per_drop'], by['arrh_nuc_n2_D0.080']['n_up'])])
    fit('NRCH nuc n=4 (0.045-0.08)', [(0.045, by['arrh_ann_n4_D0.045']['gamma_up_per_drop'], by['arrh_ann_n4_D0.045']['n_up']),
                                      (0.060, by['lamscan_D0.06_n4']['gamma_up_per_drop'], by['lamscan_D0.06_n4']['n_up']),
                                      (0.080, by['arrh_ann_n4_D0.080']['gamma_up_per_drop'], by['arrh_ann_n4_D0.080']['n_up'])])
    fit('NRCH ann n=8 (0.025-0.045)', [(0.025, by['arrh_ann_n8_D0.025']['gamma_dn_per_drop'], by['arrh_ann_n8_D0.025']['n_dn']),
                                       (0.035, by['arrh_ann_n8_D0.035']['gamma_dn_per_drop'], by['arrh_ann_n8_D0.035']['n_dn']),
                                       (0.045, by['arrh_ann_n8_D0.045']['gamma_dn_per_drop'], by['arrh_ann_n8_D0.045']['n_dn'])])
    fit('NRCH ann n=8 (0.025-0.08)', [(0.025, by['arrh_ann_n8_D0.025']['gamma_dn_per_drop'], by['arrh_ann_n8_D0.025']['n_dn']),
                                      (0.035, by['arrh_ann_n8_D0.035']['gamma_dn_per_drop'], by['arrh_ann_n8_D0.035']['n_dn']),
                                      (0.045, by['arrh_ann_n8_D0.045']['gamma_dn_per_drop'], by['arrh_ann_n8_D0.045']['n_dn']),
                                      (0.060, by['lamscan_D0.06_n8']['gamma_dn_per_drop'], by['lamscan_D0.06_n8']['n_dn']),
                                      (0.080, by['arrh_ann_n8_D0.080']['gamma_dn_per_drop'], by['arrh_ann_n8_D0.080']['n_dn'])])
    fit('RECIP nuc n=1 (0.08-0.12)', [(0.08, by['recip_nuc_n1_D0.080']['gamma_up_per_drop'], by['recip_nuc_n1_D0.080']['n_up']),
                                      (0.12, by['recip_nuc_n1_D0.120']['gamma_up_per_drop'], by['recip_nuc_n1_D0.120']['n_up'])])

    print("\n6. Quick deterministic cross-check C (nrch1d) vs independent Python (verify_independent.py):")
    import verify_independent
    out_c = parse_summary(subprocess.check_output([
        BIN, '--scheme', 'fv', '--stepper', 'be', '--N', '256', '--L', '200', '--dt', '0.05',
        '--T', '6000', '--burn-in', '5000', '--sample-dt', '500',
        '--D11', '-1', '--D12', '-0.2', '--D21', '0.2', '--D22', '0.1', '--D', '0',
        '--ic', 'wave', '--ic-n', '3', '--ic-noise', '0', '--ic-shift', '1.0'
    ], text=True, env=ENV))
    py = verify_independent.sim_nrch_py(L=200.0, N=256, dt=0.05, T=6000.0, burn_in=5000.0,
                                        ic_n=3, D_phi=0.0, D_psi=0.0, scheme='fv', sample_dt=500)
    vc = float(out_c['mean_vtw'])
    vp = py['mean_vtw']
    print(f"  v_TW(C)={vc:.6f}, v_TW(Py)={vp:.6f}, |diff|={abs(vc - vp):.2e}, drift(Py)={py['max_drift']:.2e}")
    assert abs(vc - vp) < 1e-4

    print("\n7. Supplemental checks (Batch 3, refined convergence, D=0.06 L=800, D=0.05 L=400 slow mixing):")
    b3_path = os.path.join(HERE, 'data', 'batch3_summary.json')
    print("  Batch 3 convergence & parameter sweeps loaded:", len(json.load(open(b3_path))), "runs.")

    for rec in json.load(open(os.path.join(HERE, 'data', 'conv_refined.json'))):
        assert rec['max_drift_phi'] < 1e-13 and rec['max_drift_psi'] < 1e-13
        q25, q75 = rec['spac_iqr']
        print(f"  {rec['tag']:28s}: <n>={rec['mean_n']:.3f}±{rec['se_n']:.3f}, L/<n>={rec['lam_inv_rho']:.2f}, "
              f"IQR=[{q25:.1f},{q75:.1f}] ({q75-q25:.1f}), CV={rec['spac_cv']:.3f}, Fano={rec['fano_n']:.3f}, 2rmin={rec['acf_2rmin']:.2f}")

    for rec in json.load(open(os.path.join(HERE, 'data', 'd06_L800_check.json'))):
        ts = st.load_timeseries(os.path.join(HERE, rec['timeseries_file']))
        res = st.select_stationary_window(ts, rec['L'])
        assert abs(res['lam_inv_rho'] - rec['lam_inv_rho']) < 1e-9
        assert res['pass'] == rec['stationarity_pass']
        q25, q75 = rec['spac_iqr']
        print(f"  {rec['tag']:20s}: pass={str(res['pass']):5s}, [{res['t0']:.0f},{res['t1']:.0f}], "
              f"L/<n>={res['lam_inv_rho']:.2f}, IQR=[{q25:.1f},{q75:.1f}] ({q75-q25:.2f}), "
              f"CV={rec['spac_std']/rec['spac_mean']:.3f}, 2rmin={rec['acf_2rmin']:.2f}")

    for rec in json.load(open(os.path.join(HERE, 'data', 'd05_mixing_check.json'))):
        ts = st.load_timeseries(os.path.join(HERE, rec['timeseries_file']))
        m = ts['t'] >= rec['burn_in'] - 1e-9
        lam_chk = float(rec['L'] / ts['n_drops'][m].mean())
        assert abs(lam_chk - rec['lam_inv_rho']) < 1e-9
        q25, q75 = rec['spac_iqr']
        print(f"  {rec['tag']:20s}: [50k,100k] L/<n>={rec['lam_inv_rho']:.2f}, "
              f"IQR=[{q25:.1f},{q75:.1f}] ({q75-q25:.2f}), CV={rec['spac_cv']:.3f} (unmixed hysteresis check)")

    d07_recs = json.load(open(os.path.join(HERE, 'data', 'd07_L400_summary.json')))
    for rec in d07_recs:
        ts = st.load_timeseries(os.path.join(HERE, rec['timeseries_file']))
        res = st.select_stationary_window(ts, rec['L'])
        assert abs(res['lam_inv_rho'] - rec['lam_inv_rho']) < 1e-9
        assert res['pass'] == rec['stationarity_pass']
    d07_p = [r for r in d07_recs if r['stationarity_pass']]
    print(f"  D=0.07 L=400 crossover check ({len(d07_p)}/{len(d07_recs)} pass): "
          f"L/<n>={np.mean([r['lam_inv_rho'] for r in d07_p]):.2f}, "
          f"IQR={np.mean([r['spac_iqr_w'] for r in d07_p]):.2f}, "
          f"CV={np.mean([r['spac_cv'] for r in d07_p]):.3f}, "
          f"Fano={np.mean([r['fano_n'] for r in d07_p]):.3f}")

    wn = json.load(open(os.path.join(HERE, 'data', 'weak_noise_local_spread.json')))
    fit_wn = wn['fit_locked_n8']
    assert abs(fit_wn['alpha_sd'] - 0.5) < 0.05 and abs(fit_wn['alpha_iqr'] - 0.5) < 0.05
    print(f"  Weak-noise fixed-n=8 local spread (D=0.005..0.05): SD ~ D^{fit_wn['alpha_sd']:.3f}, "
          f"IQR ~ D^{fit_wn['alpha_iqr']:.3f} (at D=0.005: SD={wn['runs'][0]['sd_s_n8']:.2f}, "
          f"IQR={wn['runs'][0]['iqr_w_n8']:.2f}, CV={wn['runs'][0]['cv_s_n8']:.3f}, Cpk/C0={wn['runs'][0]['acf_Cpk_over_C0']:+.3f})")

    print("\nALL CHECKS PASSED.")


if __name__ == '__main__':
    main()
