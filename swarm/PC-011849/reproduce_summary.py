"""
Self-contained summary & verification script for submission/.
Run from submission/ or workspace root:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 reproduce_summary.py

Recomputes from scratch:
  1. Exact 1D binodals (phi_1, phi_2, mu_0), minority phase area fraction A_min at phi_0=0,
     Cates-Nardini / Tjhung-Nardini-Cates nonequilibrium tensions (sigma_D, sigma_B, sigma_cw),
     exact identity sigma_D - sigma_B = Delta_phi * zeta * int (phi')^2 dz, and exact lam=0, nu=0
     corollary sigma_B / sigma_D = exp(|xi| * Delta_phi) to machine precision.
  2. Exact Helmholtz decomposition residual check on a smooth asymmetric 2D field
     (max|div J_sol| < 1e-16 and mean(J_zeta) = 0).
  3. Exact sharp-interface 2D periodic two-droplet Laplace constant C_geom(R2/R1=1.5, L/R1=6)
     via Method of Fundamental Solutions (MFS).
  4. Full coarsening analysis, window slopes d(L_C^3)/dt (including last 90%, 75%, 50%), and
     model comparison on every spinodal CSV in data/, plus multi-seed ensemble averages
     (mean +/- SEM) where multiple seeds exist.
Writes exact_tables.json in the same directory.
"""
import os, sys, json, glob
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from sharp_interface import compute_tensions
from amb2d_solver import AMB2D
from analyze_coarsening import load_csv, eff_exp, fit_models
from two_drop_convergence import exact_two_drop_laplace_mfs


def window_dL3dt(t, L, lo, hi):
    m = (t >= lo) & (t <= hi) & np.isfinite(L)
    if np.sum(m) < 2:
        return None
    sl, _ = np.polyfit(t[m], L[m] ** 3, 1)
    return float(sl)


def analyze_ensemble(data_dir, pattern, t_common_max, windows):
    files = sorted(glob.glob(os.path.join(data_dir, pattern)))
    if not files:
        return None
    runs = [load_csv(f) for f in files]
    # Common log-spaced grid up to min(t_end, t_common_max)
    t_hi = min(t_common_max, min(float(r['t'][-1]) for r in runs))
    t_grid = np.geomspace(10.0, t_hi, 80)
    LC_all = np.vstack([np.interp(t_grid, r['t'], r['L_C']) for r in runs])
    LS_all = np.vstack([np.interp(t_grid, r['t'], r['L_S']) for r in runs])
    LI_all = np.vstack([np.interp(t_grid, r['t'], r['L_I']) for r in runs])
    Ap_all = np.vstack([np.interp(t_grid, r['t'], r['A_pos']) for r in runs])
    n = len(runs)
    LC_mean = np.mean(LC_all, axis=0)
    LC_sem = np.std(LC_all, axis=0, ddof=1) / np.sqrt(n) if n > 1 else np.zeros_like(t_grid)
    LS_mean = np.mean(LS_all, axis=0)
    LS_sem = np.std(LS_all, axis=0, ddof=1) / np.sqrt(n) if n > 1 else np.zeros_like(t_grid)
    z_LC = eff_exp(t_grid, LC_mean, half=3)

    # Per-seed window slopes -> mean +/- SEM
    win_stats = {}
    for wname, (lo, hi) in windows.items():
        if hi > t_hi * 1.001:
            continue
        seed_slopes = []
        for r in runs:
            s = window_dL3dt(r['t'], r['L_C'], lo, hi)
            if s is not None:
                seed_slopes.append(s)
        sl_mean_curve = window_dL3dt(t_grid, LC_mean, lo, hi)
        if seed_slopes:
            arr = np.array(seed_slopes)
            win_stats[wname] = {
                't_window': [lo, hi],
                'per_seed': [float(x) for x in arr],
                'mean': float(np.mean(arr)),
                'sem': float(np.std(arr, ddof=1) / np.sqrt(len(arr))) if len(arr) > 1 else 0.0,
                'from_mean_LC': sl_mean_curve,
            }

    # Sample points along ensemble mean curve
    samples = []
    for tq in [100, 300, 1000, 2000, 3000, 5000, 10000, 15000, 20000, 30000]:
        if tq <= t_hi * 1.02:
            i = int(np.argmin(np.abs(t_grid - tq)))
            samples.append({
                't': float(t_grid[i]),
                'L_C_mean': float(LC_mean[i]), 'L_C_sem': float(LC_sem[i]),
                'L_S_mean': float(LS_mean[i]), 'L_S_sem': float(LS_sem[i]),
                'inv_z_LC_mean': None if not np.isfinite(z_LC[i]) else float(z_LC[i]),
                'A_pos_mean': float(np.mean(Ap_all[:, i])),
            })

    t_min_fit = max(500.0, t_hi * 0.1)
    fits_LC = fit_models(t_grid, LC_mean, t_min_fit, t_hi)
    return {
        'n_seeds': n,
        'files': [os.path.basename(f) for f in files],
        't_common_max': float(t_hi),
        'windows_dLC3dt': win_stats,
        'samples': samples,
        'fits_LC_mean': fits_LC,
    }


def main():
    out = {}

    # 1. Analytical binodals & nonequilibrium tensions
    cases = [
        ("MB_passive",              0.0,  0.0,  0.0),
        ("AMB_YMP_l0.5",            0.5,  0.0,  0.0),
        ("AMB_YMP_l1.0",            1.0,  0.0,  0.0),
        ("AMB_YMP_l2.0",            2.0,  0.0,  0.0),
        ("AMB+_YMP_l0_x-0.5",       0.0,  0.0, -0.5),
        ("AMB+_YMP_l0_x-1.0",       0.0,  0.0, -1.0),
        ("AMB+_YMP_l0_x-1.5",       0.0,  0.0, -1.5),
        ("AMB+_YMP_l0_x-2.0",       0.0,  0.0, -2.0),
        ("AMB+_YMP_l0_x-2.5",       0.0,  0.0, -2.5),
        ("AMB+_YMP_l0_x-3.0",       0.0,  0.0, -3.0),
        ("AMB+_YMP_l0_x-4.0",       0.0,  0.0, -4.0),
        ("AMB+_YMP_l0_x-5.0",       0.0,  0.0, -5.0),
        ("AMB+_YMP_l0_x-6.0",       0.0,  0.0, -6.0),
        ("AMB+_YMP_l2_x-2",         2.0,  0.0, -2.0),
        ("AMB+_YMP_l2_x-3",         2.0,  0.0, -3.0),
        ("AMB+_YMP_l-4_x-1_uPS",   -4.0,  0.0, -1.0),
        ("AMB+_YMP_l-4_x-2_uPS",   -4.0,  0.0, -2.0),
        ("AMB_BM_l0.5_nu0.5",       0.5,  0.5,  0.0),
        ("AMB_BM_l1.0_nu0.5",       1.0,  0.5,  0.0),
        ("AMB_BM_l1.5_nu0.5",       1.5,  0.5,  0.0),
        ("AMB_BM_l2.0_nu0.5",       2.0,  0.5,  0.0),
        ("AMB+_BM_l-0.5_z1",       -0.5,  0.5,  1.0),
        ("AMB+_BM_l-1.0_z1",       -1.0,  0.5,  1.0),
        ("AMB+_BM_l-1.5_z1",       -1.5,  0.5,  1.0),
        ("AMB+_BM_l-2.0_z1",       -2.0,  0.5,  1.0),
        ("AMB+_BM_l0.5_z1",         0.5,  0.5,  1.0),
        ("AMB+_BM_l1.0_z1",         1.0,  0.5,  1.0),
        ("AMB+_BM_l2.0_z1",         2.0,  0.5,  1.0),
        ("AMB+_TNC_l1_z4_rev",      1.0,  0.0,  4.0),
    ]
    tensions = {}
    for name, lam, nu, zeta in cases:
        res = compute_tensions(lam=lam, nu=nu, zeta=zeta)
        res['lam'] = lam; res['nu'] = nu; res['zeta'] = zeta
        res['sigCW_over_sigD'] = res['sigma_cw'] / res['sigma_D'] if res['sigma_D'] != 0 else None
        res['sigB_over_sigD'] = res['sigma_B'] / res['sigma_D'] if res['sigma_D'] != 0 else None
        if lam == 0.0 and nu == 0.0:
            exp_val = float(np.exp(abs(zeta) * res['dphi'])) if zeta <= 0 else float(np.exp(-zeta * res['dphi']))
            res['exact_exp_rel_err'] = float(abs(res['sigB_over_sigD'] / exp_val - 1.0))
        tensions[name] = res
    out['tensions'] = tensions

    # 2. Verify exact Helmholtz identity & zero mean active current on a smooth asymmetric 2D field
    N, dx = 128, 1.0
    x = (np.arange(N) - N / 2) * dx
    X, Y = np.meshgrid(x, x, indexing='ij')
    phi_test = 0.8 * np.tanh((np.sqrt((X / 1.2) ** 2 + (Y / 0.8) ** 2) - 20.0) / np.sqrt(2.0))
    sim = AMB2D(N, dx, lam=2.0, nu=0.0, zeta=-2.0, dealias=True)
    Jx, Jy, Jpx, Jpy, Jsx, Jsy, curlJ, divJsol = sim.current_helmholtz_spec(phi_test)
    ph_hat = np.fft.rfft2(phi_test) * sim.mask_f
    lap = np.fft.irfft2(-sim.k2 * ph_hat, s=(N, N))
    gx = np.fft.irfft2(1j * sim.kx * ph_hat, s=(N, N))
    gy = np.fft.irfft2(1j * sim.ky * ph_hat, s=(N, N))
    mean_jzx = float(np.mean(-2.0 * lap * gx))
    mean_jzy = float(np.mean(-2.0 * lap * gy))
    out['helmholtz_check'] = {
        'max_div_Jsol': float(np.max(np.abs(divJsol))),
        'max_Jsol': float(np.max(np.hypot(Jsx, Jsy))),
        'max_Jpot': float(np.max(np.hypot(Jpx, Jpy))),
        'max_curl_J': float(np.max(np.abs(curlJ))),
        'mean_Jzeta': [mean_jzx, mean_jzy],
        'recon_err': float(np.max(np.hypot(Jx - (Jpx + Jsx), Jy - (Jpy + Jsy)))),
    }

    # 3. Exact sharp-interface 2D periodic two-droplet Laplace reference (MFS)
    out['two_drop_mfs_exact'] = exact_two_drop_laplace_mfs(R1=1.0, R2=1.5, L=6.0, M=48)
    out['two_drop_mfs_exact_L6'] = out['two_drop_mfs_exact']
    out['two_drop_mfs_exact_L8'] = exact_two_drop_laplace_mfs(R1=1.0, R2=1.5, L=8.0, M=48)
    td_conv_path = os.path.join(HERE, 'two_drop_convergence.json')
    if os.path.isfile(td_conv_path):
        with open(td_conv_path) as f:
            out['two_drop_convergence'] = json.load(f)

    # 4. Analyze every spinodal CSV in data/
    data_dir = os.path.join(HERE, 'data')
    spinodal = {}
    for f in sorted(glob.glob(os.path.join(data_dir, '*.csv'))):
        tag = os.path.basename(f)[:-4]
        d = load_csv(f)
        t, LC, LS, LI = d['t'], d['L_C'], d['L_S'], d['L_I']
        z_LC = eff_exp(t, LC, half=3)
        z_LS = eff_exp(t, LS, half=3)
        samples = []
        for tq in [100, 300, 500, 1000, 2000, 3000, 5000, 10000, 15000, 20000, 30000, 50000, 68737, 100000]:
            if tq <= t[-1] * 1.02:
                i = int(np.argmin(np.abs(t - tq)))
                samples.append({
                    't': float(t[i]), 'L_C': float(LC[i]), 'L_S': float(LS[i]), 'L_I': float(LI[i]),
                    'inv_z_LC': None if not np.isfinite(z_LC[i]) else float(z_LC[i]),
                    'inv_z_LS': None if not np.isfinite(z_LS[i]) else float(z_LS[i]),
                    'phi_p': float(d['phi_p'][i]), 'phi_m': float(d['phi_m'][i]), 'A_pos': float(d['A_pos'][i]),
                })
        t_end = float(t[-1])
        t_min = max(500.0, t_end * 0.1)
        fits_LC = fit_models(t, LC, t_min, t_end)
        fits_LS = fit_models(t, LS, t_min, t_end)
        spinodal[tag] = {
            't_end': t_end,
            'mass_drift_max': float(np.max(np.abs(d['phi_mean'] - d['phi_mean'][0]))),
            'dLC3dt_early_300_1000': window_dL3dt(t, LC, 300, 1000),
            'dLC3dt_mid_1000_5000': window_dL3dt(t, LC, 1000, 5000),
            'dLC3dt_last_90pct': window_dL3dt(t, LC, 0.10 * t_end, t_end),
            'dLC3dt_last_75pct': window_dL3dt(t, LC, 0.25 * t_end, t_end),
            'dLC3dt_last_50pct': window_dL3dt(t, LC, 0.50 * t_end, t_end),
            'dLC3dt_last_dec': window_dL3dt(t, LC, t_min, t_end),
            'samples': samples,
            'fits_LC': fits_LC,
            'fits_LS': fits_LS,
        }
    out['spinodal'] = spinodal

    # 5. Multi-seed ensembles
    ens_windows = {
        'early_300_1000': (300.0, 1000.0),
        'mid_1000_5000': (1000.0, 5000.0),
        'late_5000_15000': (5000.0, 15000.0),
        'dec_1500_15000': (1500.0, 15000.0),
        'late_10000_30000': (10000.0, 30000.0),
        'late_15000_30000': (15000.0, 30000.0),
    }
    ensembles = {}
    for ename, pat, tmax in [
        ('s256_MB_off118', 's256_MB_off118_s*.csv', 30000.0),
        ('s512_MB_off118', 's512_MB_off118_s*.csv', 15000.0),
        ('s256_l0x-2', 's256_l0x-2_s*.csv', 15000.0),
    ]:
        e = analyze_ensemble(data_dir, pat, tmax, ens_windows)
        if e is not None:
            ensembles[ename] = e
    out['ensembles'] = ensembles

    out_path = os.path.join(HERE, 'exact_tables.json')
    with open(out_path, 'w') as fo:
        json.dump(out, fo, indent=2)
    print(f"Wrote {out_path}")
    print(f"Helmholtz check: max|div Jsol|={out['helmholtz_check']['max_div_Jsol']:.2e}, mean_Jzeta={out['helmholtz_check']['mean_Jzeta']}, max|Jsol|={out['helmholtz_check']['max_Jsol']:.3e}")
    print(f"Exact 2-drop MFS L=6: C_geom={out['two_drop_mfs_exact_L6']['C_geom']:.8f}, c0={out['two_drop_mfs_exact_L6']['c0']:.8f}, bc_res={out['two_drop_mfs_exact_L6']['bc_res']:.2e}")
    print(f"Exact 2-drop MFS L=8: C_geom={out['two_drop_mfs_exact_L8']['C_geom']:.8f}, c0={out['two_drop_mfs_exact_L8']['c0']:.8f}, bc_res={out['two_drop_mfs_exact_L8']['bc_res']:.2e}")
    if 'two_drop_convergence' in out and 'extrapolations_invR' in out['two_drop_convergence']:
        for tag, e in out['two_drop_convergence']['extrapolations_invR'].items():
            pts = ", ".join(f"R={R}:{v:.5f}({p:+.2f}%)" for R, v, p in zip(e['Rs'], e['norm_win'], e['rel_err_pct']))
            print(f"  2-drop {tag:20s}: {pts} | 1/R C_inf={e['C_inf_linear_invR']:.5f}({e['C_inf_rel_err_pct']:+.2f}%)")
    for k in ['AMB+_YMP_l0_x-1.0', 'AMB+_YMP_l0_x-2.0', 'AMB+_YMP_l0_x-3.0', 'AMB+_YMP_l0_x-4.0', 'AMB+_YMP_l0_x-6.0']:
        r = tensions[k]
        print(f"  {k:20s}: sigD={r['sigma_D']:.4e} sigB={r['sigma_B']:.4f} sigCW/sigD={r['sigCW_over_sigD']:.1f} exp_rel_err={r['exact_exp_rel_err']:.2e}")
    for tag, s in spinodal.items():
        print(f"  CSV {tag:22s}: t_end={s['t_end']:8.1f} dLC3/dt[90/75/50%]={s['dLC3dt_last_90pct']:.4f}/{s['dLC3dt_last_75pct']:.4f}/{s['dLC3dt_last_50pct']:.4f}")
    for ename, e in ensembles.items():
        print(f"  ENS {ename:18s} (n={e['n_seeds']}, t_max={e['t_common_max']:.0f}):")
        for wn, ws in e['windows_dLC3dt'].items():
            print(f"    {wn:18s}: {ws['mean']:.4f} +/- {ws['sem']:.4f}  (per-seed: {[round(x,4) for x in ws['per_seed']]})")


if __name__ == "__main__":
    main()
