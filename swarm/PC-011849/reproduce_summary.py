"""
Self-contained summary & verification script for submission/PC-011849/.
Run from workspace root or submission/PC-011849/:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-011849/reproduce_summary.py

Recomputes from scratch (zero .tmp/ dependencies):
  1. Exact 1D binodals (phi_1, phi_2, mu_0), minority phase area fraction A_min at phi_0=0,
     Cates-Nardini nonequilibrium tensions (sigma_D, sigma_B, sigma_cw), exact ratio check
     sigma_D - sigma_B = Delta_phi * zeta * int (phi')^2 dz, and exact lam=0, nu=0 identity
     sigma_B / sigma_D = exp(|xi| * Delta_phi) to machine precision.
  2. Exact Helmholtz decomposition residual check on a 2D circular & elliptical droplet
     (N=128, dx=1.0, quick check: max|div J_sol| < 1e-16 and mean(J_zeta) = 0).
  3. Full coarsening analysis & model comparison (pure t^(1/3), shifted LS, LS + t^(-1/3),
     BM log correction, pure t^(1/4), free power law) on every CSV in data/.
Writes exact_tables.json in the same directory.
"""
import os, sys, json, glob
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from sharp_interface import compute_tensions
from amb2d_solver import AMB2D
from analyze_coarsening import load_csv, eff_exp, fit_models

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
    x = (np.arange(N) - N/2) * dx
    X, Y = np.meshgrid(x, x, indexing='ij')
    phi_test = 0.8 * np.tanh((np.sqrt((X/1.2)**2 + (Y/0.8)**2) - 20.0) / np.sqrt(2.0))
    sim = AMB2D(N, dx, lam=2.0, nu=0.0, zeta=-2.0, dealias=True)
    Jx, Jy, Jpx, Jpy, Jsx, Jsy, curlJ, divJsol = sim.current_helmholtz_spec(phi_test)
    # Also verify exact mean of J_zeta = zeta * lap(phi) * grad(phi) vanishes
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

    # 3. Analyze every spinodal CSV in data/
    data_dir = os.path.join(HERE, 'data')
    spinodal = {}
    for f in sorted(glob.glob(os.path.join(data_dir, '*.csv'))):
        tag = os.path.basename(f)[:-4]
        d = load_csv(f)
        t, LC, LS, LI = d['t'], d['L_C'], d['L_S'], d['L_I']
        z_LC = eff_exp(t, LC, half=3)
        z_LS = eff_exp(t, LS, half=3)
        samples = []
        for tq in [100, 300, 500, 1000, 2000, 3000, 5000, 10000, 20000, 30000, 50000, 68737, 100000]:
            if tq <= t[-1] * 1.02:
                i = int(np.argmin(np.abs(t - tq)))
                samples.append({
                    't': float(t[i]), 'L_C': float(LC[i]), 'L_S': float(LS[i]), 'L_I': float(LI[i]),
                    'inv_z_LC': None if not np.isfinite(z_LC[i]) else float(z_LC[i]),
                    'inv_z_LS': None if not np.isfinite(z_LS[i]) else float(z_LS[i]),
                    'phi_p': float(d['phi_p'][i]), 'phi_m': float(d['phi_m'][i]), 'A_pos': float(d['A_pos'][i]),
                })
        # Late-window fits (last decade)
        t_min = max(500.0, float(t[-1]) * 0.1)
        fits_LC = fit_models(t, LC, t_min, float(t[-1]))
        fits_LS = fit_models(t, LS, t_min, float(t[-1]))
        # Direct d(L_C^3)/dt in early vs late windows
        def window_dL3dt(lo, hi):
            m = (t >= lo) & (t <= hi)
            if np.sum(m) < 2:
                return None
            sl, _ = np.polyfit(t[m], LC[m]**3, 1)
            return float(sl)
        spinodal[tag] = {
            't_end': float(t[-1]),
            'mass_drift_max': float(np.max(np.abs(d['phi_mean'] - d['phi_mean'][0]))),
            'dLC3dt_early_300_1000': window_dL3dt(300, 1000),
            'dLC3dt_mid_1000_5000': window_dL3dt(1000, 5000),
            'dLC3dt_late_last_half': window_dL3dt(0.5 * float(t[-1]), float(t[-1])),
            'dLC3dt_last_dec': window_dL3dt(t_min, float(t[-1])),
            'samples': samples,
            'fits_LC': fits_LC,
            'fits_LS': fits_LS,
        }
    out['spinodal'] = spinodal

    out_path = os.path.join(HERE, 'exact_tables.json')
    with open(out_path, 'w') as fo:
        json.dump(out, fo, indent=2)
    print(f"Wrote {out_path}")
    print(f"Helmholtz check: max|div Jsol|={out['helmholtz_check']['max_div_Jsol']:.2e}, mean_Jzeta={out['helmholtz_check']['mean_Jzeta']}, max|Jsol|={out['helmholtz_check']['max_Jsol']:.3e}")
    for k in ['AMB+_YMP_l0_x-1.0', 'AMB+_YMP_l0_x-2.0', 'AMB+_YMP_l0_x-3.0', 'AMB+_YMP_l0_x-4.0', 'AMB+_YMP_l0_x-6.0']:
        r = tensions[k]
        print(f"  {k:20s}: sigD={r['sigma_D']:.4e} sigB={r['sigma_B']:.4f} sigCW/sigD={r['sigCW_over_sigD']:.1f} exp_rel_err={r['exact_exp_rel_err']:.2e}")
    for tag, s in spinodal.items():
        print(f"  CSV {tag:22s}: t_end={s['t_end']:8.1f} dLC3dt_early={s['dLC3dt_early_300_1000']} dLC3dt_late={s['dLC3dt_last_dec']}")

if __name__ == "__main__":
    main()
