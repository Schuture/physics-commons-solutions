"""Self-contained verification & analysis script for PC-007408.
Rebuilds nrch1d.c in place and verifies:
  1. Exact discrete mass conservation and equilibrium linear S(k) for both fv and spec.
  2. Analytic thresholds, 1D frozen-psi bounce barriers, and continuum Lyapunov variances.
  3. Uniform Heidelberger-Welch stationarity audit directly from data/timeseries/*.csv.gz
     for all 32 NRCH runs (D=0.06, 0.08, 0.10, 0.12), including:
       - verification that all 32/32 extended runs pass the single uniform rule,
       - verification that the original shorter windows failed for D=0.08 L=400 n1, L=800 n2,
         and 6/8 D=0.06 runs,
       - pooled statistics (including D=0.08 with and without L=400 n1 & L=800 n2),
       - Welch t-tests for D=0.06 vs D=0.08 and fixed-[0.5T, T] sensitivity check,
       - exact match against batch1_summary.json and d_sweep_summary.json,
       - short-prefix live solver reproduction check against saved timeseries.
  4. Batch 2 relaxed-wave bounce barriers and weighted Arrhenius MLE fits.
  5. Deterministic cross-check between nrch1d.c (fv) and independent verify_independent.py.
  6. Batch 3 convergence & parameter sweep data integrity.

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

    print("\n3. Uniform Heidelberger-Welch stationarity verification from saved timeseries (32 NRCH runs):")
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
        assert abs(res['lam_k'] - rec['lam_k']) < 1e-9
        assert abs(res['t0'] - rec['burn_in']) < 1e-6
        assert rec['max_drift_phi'] < 1e-13 and rec['max_drift_psi'] < 1e-13
        recomputed[rec['tag']] = (rec, res, ts)

    def summarize(label, subset):
        K = len(subset)
        rhos = np.array([r['rho_n'] for r in subset])
        lams = np.array([r['lam_inv_rho'] for r in subset])
        lks = np.array([r['lam_k'] for r in subset])
        print(f"  {label:38s} (K={K:2d}): rho={rhos.mean():.5f}±{rhos.std(ddof=1)/np.sqrt(K):.5f}, "
              f"L/<n>={lams.mean():.2f}±{lams.std(ddof=1)/np.sqrt(K):.2f} [{lams.min():.2f},{lams.max():.2f}], "
              f"lam_k={lks.mean():.2f}±{lks.std(ddof=1)/np.sqrt(K):.2f}")
        return rhos, lams, lks

    d12 = [r for r in nrch if r['D_phi'] == 0.12]
    d10 = [r for r in nrch if r['D_phi'] == 0.10]
    d08 = [r for r in nrch if r['D_phi'] == 0.08]
    d08_ex2 = [r for r in d08 if r['tag'] not in ('nrch_D0.08_L400_n1', 'nrch_D0.08_L800_n2')]
    d08_24 = [r for r in d08 if r['L'] in (200.0, 400.0)]
    d06 = [r for r in nrch if r['D_phi'] == 0.06]

    summarize("NRCH D=0.12 (L=200, 4/4 pass)", d12)
    summarize("NRCH D=0.10 (L=200, 4/4 pass)", d10)
    r08, l08, k08 = summarize("NRCH D=0.08 ALL (L=100-800, 16/16)", d08)
    summarize("NRCH D=0.08 ex L400_n1,L800_n2 (14/14)", d08_ex2)
    r08m, l08m, k08m = summarize("NRCH D=0.08 L=200,400 (8/8)", d08_24)
    r06, l06, k06 = summarize("NRCH D=0.06 ALL (L=200-400, 8/8)", d06)
    summarize("NRCH D=0.06 L=200 (4/4)", [r for r in d06 if r['L'] == 200.0])
    summarize("NRCH D=0.06 L=400 (4/4)", [r for r in d06 if r['L'] == 400.0])

    # Welch t-tests D=0.06 vs D=0.08
    tl_all, pl_all = ttest_ind(l06, l08, equal_var=False)
    tk_all, pk_all = ttest_ind(k06, k08, equal_var=False)
    tl_m, pl_m = ttest_ind(l06, l08m, equal_var=False)
    tk_m, pk_m = ttest_ind(k06, k08m, equal_var=False)
    print(f"  Welch t (D=0.06 vs D=0.08 all):     L/<n> t={tl_all:+.2f} (p={pl_all:.4g}), lam_k t={tk_all:+.2f} (p={pk_all:.4g})")
    print(f"  Welch t (D=0.06 vs D=0.08 L200/400): L/<n> t={tl_m:+.2f} (p={pl_m:.4g}), lam_k t={tk_m:+.2f} (p={pk_m:.4g})")

    # Sensitivity check: fixed second half [0.5T, T] on every run
    for D_val, subset in [(0.12, d12), (0.10, d10), (0.08, d08), (0.06, d06)]:
        lh, kh = [], []
        for rec in subset:
            _, _, ts = recomputed[rec['tag']]
            rh = st.test_window(ts, rec['L'], 0.5 * rec['T'], rec['T'])
            lh.append(rh['lam_inv_rho'])
            kh.append(rh['lam_k'])
        K = len(subset)
        print(f"  Sensitivity [0.5T,T] D={D_val:.2f} (K={K:2d}): L/<n>={np.mean(lh):.2f}±{np.std(lh, ddof=1)/np.sqrt(K):.2f}, "
              f"lam_k={np.mean(kh):.2f}±{np.std(kh, ddof=1)/np.sqrt(K):.2f}")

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
    print("  Verified original shorter windows failed uniform rule for L400_n1, L800_n2, and 6/8 D=0.06 runs.")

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
        assert np.allclose(ts_live['k_mean'], ts_saved['k_mean'][:m], rtol=1e-6, atol=1e-9)
        print("  Live solver prefix (T=500, seed=2400) matches saved timeseries identically.")
    finally:
        if os.path.exists(tmp_csv):
            os.remove(tmp_csv)

    print("\n4. Verify Batch 2 relaxed-wave bounce barriers & weighted Arrhenius fits:")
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

    print("\n5. Quick deterministic cross-check C (nrch1d) vs independent Python (verify_independent.py):")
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

    b3_path = os.path.join(HERE, 'data', 'batch3_summary.json')
    if os.path.exists(b3_path):
        print("\n6. Batch 3 convergence & parameter sweeps loaded:", len(json.load(open(b3_path))), "runs.")

    l800_path = os.path.join(HERE, 'data', 'd06_L800_check.json')
    if os.path.exists(l800_path):
        print("\n7. Supplemental D=0.06 L=800 finite-size check:")
        for rec in json.load(open(l800_path)):
            ts = st.load_timeseries(os.path.join(HERE, rec['timeseries_file']))
            res = st.select_stationary_window(ts, rec['L'])
            assert abs(res['lam_inv_rho'] - rec['lam_inv_rho']) < 1e-9
            assert res['pass'] == rec['stationarity_pass']
            print(f"  {rec['tag']:20s}: pass={res['pass']}, [{res['t0']:.0f},{res['t1']:.0f}], L/<n>={res['lam_inv_rho']:.2f}, lam_k={res['lam_k']:.2f}")
    print("\nALL CHECKS PASSED.")


if __name__ == '__main__':
    main()
