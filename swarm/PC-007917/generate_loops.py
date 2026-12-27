#!/usr/bin/env python3
"""
Generator script for the six 12-phase twin minor-loop datasets (loops_*.npz)
and the substep/integrator convergence table (conv_loops_substep.json) for PC-007917.

Per-regime parameters (all with N=128, k_n=1000.0, k_t_ratio=2/7, eta0=1.0,
delta_r=1e-2, seed=42, n_steps=120 steps/cycle, 2 warmup cycles + 12 evenly
spaced phases m=0..11 in the 3rd cycle, s_grid=geomspace(1e-5, 0.25, 16),
gdot_probe = 1e4 * k_n = 1e7):
  - p75_g20   : phi=0.75, g0=0.20, om=0.5, mu=0.5, law='hookean'
  - p80_g05   : phi=0.80, g0=0.05, om=0.1, mu=0.5, law='hookean'
  - p80_mu02  : phi=0.80, g0=0.20, om=0.1, mu=0.2, law='hookean'
  - p86_om1   : phi=0.86, g0=0.05, om=1.0, mu=0.5, law='hookean'
  - p86_om01  : phi=0.86, g0=0.05, om=0.1, mu=0.5, law='hookean'
  - p84_hertz : phi=0.84, g0=0.05, om=0.1, mu=0.5, law='hertzian'

Default loop integration uses the 2nd-order midpoint integrator
(`integrator='midpoint'`, `ds_sub=1.5e-3`), which eliminates the O(ds_sub)
explicit-Euler time-irreversibility drift in closed fast minor loops L_+/-(s).
Pass `--integrator euler --ds-sub 3e-3` to reproduce the earlier Euler datasets.

Usage examples:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 generate_loops.py --regimes all
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 generate_loops.py --regimes p80_g05 --ds-sub 1.5e-3
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 generate_loops.py --conv-check
"""
import argparse
import json
import os
import time
import numpy as np

from sim2d_fast import FastSuspension2D
from rjtml_protocol import twin_minor_loops, solve_rjtml_nnls

HERE = os.path.dirname(os.path.abspath(__file__))

SHARED_PARAMS = {
    'N': 128,
    'k_n': 1000.0,
    'k_t_ratio': 2.0 / 7.0,
    'eta0': 1.0,
    'delta_r': 1e-2,
    'seed': 42,
    'n_steps': 120,
    'n_cyc': 2,
    'n_phases': 12,
    's_min': 1e-5,
    's_max': 0.25,
    'n_s': 16,
    'gdot_probe_factor': 1e4,
}

REGIMES = {
    'p75_g20':   {'phi': 0.75, 'g0': 0.20, 'om': 0.5, 'mu': 0.5, 'law': 'hookean'},
    'p80_g05':   {'phi': 0.80, 'g0': 0.05, 'om': 0.1, 'mu': 0.5, 'law': 'hookean'},
    'p80_mu02':  {'phi': 0.80, 'g0': 0.20, 'om': 0.1, 'mu': 0.2, 'law': 'hookean'},
    'p86_om1':   {'phi': 0.86, 'g0': 0.05, 'om': 1.0, 'mu': 0.5, 'law': 'hookean'},
    'p86_om01':  {'phi': 0.86, 'g0': 0.05, 'om': 0.1, 'mu': 0.5, 'law': 'hookean'},
    'p84_hertz': {'phi': 0.84, 'g0': 0.05, 'om': 0.1, 'mu': 0.5, 'law': 'hertzian'},
}

TRUTH_COLS = [
    'sTot', 'sH', 'sHpur', 's_res', 'sr_n', 'sr_stk', 'sr_sld',
    'sC', 'sCn', 'sStk', 'sSld', 'dG_ex', 'nc', 'nsl', 'PH', 'Psl', 'dU',
]


def _make_sim(tag):
    p = {**SHARED_PARAMS, **REGIMES[tag]}
    sim = FastSuspension2D(
        N=p['N'], phi=p['phi'], mu=p['mu'], k_n=p['k_n'],
        k_t_ratio=p['k_t_ratio'], eta0=p['eta0'], delta_r=p['delta_r'],
        law=p['law'], seed=p['seed'],
    )
    return sim, p


def _phase_sgn_prior(m):
    """Prior shear direction sgn(gdot(t^-)) for phase m/6 * pi (m=0..11)."""
    return 1.0 if (m <= 3 or m >= 10) else -1.0


def generate_regime(tag, ds_sub=1.5e-3, integrator='midpoint', out_dir=HERE):
    t0 = time.time()
    sim, p = _make_sim(tag)
    g0, om = p['g0'], p['om']
    n_steps, n_cyc, n_phases = p['n_steps'], p['n_cyc'], p['n_phases']
    step_per_phase = n_steps // n_phases
    assert n_steps % n_phases == 0
    dt = (2.0 * np.pi / om) / n_steps
    s_grid = np.geomspace(p['s_min'], p['s_max'], p['n_s'])
    gdot_probe = p['gdot_probe_factor'] * p['k_n']

    # Warmup cycles
    for k in range(n_cyc * n_steps):
        sim.step(g0 * om * np.cos(om * (k + 0.5) * dt), dt)

    Dps = np.zeros((n_phases, len(s_grid)))
    Dms = np.zeros((n_phases, len(s_grid)))
    dG0s = np.zeros(n_phases)
    sgns = np.zeros(n_phases)
    truths = np.zeros((n_phases, len(TRUTH_COLS)))
    phs = np.arange(n_phases, dtype=float) / (n_phases / 2.0)  # units of pi: 0, 1/6, ..., 11/6
    survs = np.full(n_phases, np.nan)
    ref_contacts = None

    for m in range(n_phases):
        if m > 0:
            base = n_cyc * n_steps + (m - 1) * step_per_phase
            for j in range(step_per_phase):
                sim.step(g0 * om * np.cos(om * (base + j + 0.5) * dt), dt)
        step_idx = n_cyc * n_steps + m * step_per_phase
        gdot = 0.0 if m in (3, 9) else float(g0 * om * np.cos(om * step_idx * dt))
        sgn_prior = _phase_sgn_prior(m)

        if m == 3:
            ref_contacts = set(sim.xi.keys())
        if ref_contacts is not None:
            survs[m] = sim.measure_contact_overlap(ref_contacts)

        st = sim.copy_state()
        d = sim.solve_instantaneous(gdot, return_details=True, sgn_dir=sgn_prior)
        truths[m] = [
            d['sigma'], d['sigma_H'], d['sigma_H_pure'], d['sigma_res'],
            d['sr_n'], d['sr_stk'], d['sr_sld'],
            d['sigma_C'], d['sigma_C_n'], d['sigma_C_t_stick'], d['sigma_C_t_slide'],
            d['dG_exact'], d['n_contacts'], d['n_slide'],
            d['P_H'], d['P_slide'], d['dU_el'],
        ]
        # Pass signed direction into twin_minor_loops (using sgn_prior at reversal m=3, 9)
        gdot_dir = gdot if abs(gdot) > 1e-12 else sgn_prior
        t_ph = time.time()
        _, Dp, Dm, dG0, sgn = twin_minor_loops(
            sim, st, gdot_dir, s_grid, gdot_probe,
            ds_sub=ds_sub, integrator=integrator,
        )
        Dps[m] = Dp
        Dms[m] = Dm
        dG0s[m] = dG0
        sgns[m] = sgn
        print(
            f"  [{tag}] m={m:2d} ph={phs[m]:.2f}pi sgn={sgn:+.0f} ({time.time()-t_ph:.1f}s) "
            f"dG0={dG0:.3f} (ex={d['dG_exact']:.3f}) Dp[-1]={Dp[-1]:.4f} Dm[-1]={Dm[-1]:.4f}",
            flush=True,
        )

    meta = {
        **p,
        'tag': tag,
        'gdot_probe': gdot_probe,
        'ds_sub': ds_sub,
        'integrator': integrator,
        'truth_cols': TRUTH_COLS,
    }
    out_path = os.path.join(out_dir, f'loops_{tag}.npz')
    np.savez(
        out_path,
        s_grid=s_grid, Dps=Dps, Dms=Dms, dG0s=dG0s, sgns=sgns,
        truths=truths, phs=phs, survs=survs,
        meta_json=np.array(json.dumps(meta)),
    )
    print(f"Saved {out_path} in {time.time() - t0:.1f}s", flush=True)
    return out_path


def run_substep_convergence_check(out_dir=HERE):
    """
    Demonstrate substep convergence of Euler vs 2nd-order Midpoint loop integrators
    across all 6 regimes at phase m=2 (omega*t = pi/3).
    """
    s_grid = np.geomspace(SHARED_PARAMS['s_min'], SHARED_PARAMS['s_max'], SHARED_PARAMS['n_s'])
    results = {}
    for tag in REGIMES:
        sim, p = _make_sim(tag)
        g0, om, n_steps, n_cyc = p['g0'], p['om'], p['n_steps'], p['n_cyc']
        dt = (2.0 * np.pi / om) / n_steps
        for k in range(n_cyc * n_steps + n_steps // 6):
            sim.step(g0 * om * np.cos(om * (k + 0.5) * dt), dt)
        gd = float(g0 * om * np.cos(om * (n_cyc * n_steps + n_steps // 6) * dt))
        st = sim.copy_state()
        d2 = sim.solve_instantaneous(gd, return_details=True)
        d0 = sim.solve_instantaneous(0.0, return_details=True)
        gp = p['gdot_probe_factor'] * p['k_n']

        rows = []
        for integ, ds_list in [('euler', [3e-3, 1.5e-3, 7.5e-4]), ('midpoint', [3e-3, 1.5e-3, 7.5e-4])]:
            for ds in ds_list:
                t0 = time.time()
                _, Dp, Dm, dG0, sgn = twin_minor_loops(sim, st, gd, s_grid, gp, ds_sub=ds, integrator=integ)
                rs = solve_rjtml_nnls(s_grid, Dp, Dm, dG0, sgn, lam_reg=1e-2, penalty='yield_sym')
                rr = solve_rjtml_nnls(s_grid, Dp, Dm, dG0, sgn, lam_reg=1e-2, penalty='r_weighted')
                # Direct single-loop return-position & normal-stress reversibility check on L_-(s_max)
                q = sim.clone(); q.set_state(st)
                n_s = max(1, int(np.ceil(s_grid[-1] / ds)))
                dtt = (s_grid[-1] / n_s) / gp
                step_fn = q.step_fast_midpoint if integ == 'midpoint' else q.step_fast
                for _ in range(n_s): step_fn(-sgn * gp, dtt)
                for _ in range(n_s): step_fn(+sgn * gp, dtt)
                de = q.solve_instantaneous(0.0, return_details=True)
                dx = q.x - st['x']; dx -= np.rint(dx / sim.L) * sim.L
                dy = q.y - st['y']; dy -= np.rint(dy / sim.L) * sim.L
                max_ret = float(np.max(np.hypot(dx, dy)))
                d_sr_n = float(de['sr_n'] - d0['sr_n'])
                row = {
                    'integrator': integ, 'ds_sub': ds, 'elapsed_s': round(time.time() - t0, 2),
                    'Dp_max': float(Dp[-1]), 'Dm_max': float(Dm[-1]),
                    'M_max': float(sgn * 0.5 * (Dp[-1] - Dm[-1])),
                    'dG0': float(dG0), 'dG_exact': float(d2['dG_exact']),
                    'sl_sym': float(rs['sr_sld_hat']), 'sl_rw': float(rr['sr_sld_hat']),
                    'fit_sym': float(rs['rel_fit']),
                    'max_return_disp_Lm': max_ret, 'spurious_d_sr_n_Lm': d_sr_n,
                }
                rows.append(row)
                print(
                    f"  [conv {tag:9s}] {integ:8s} ds={ds:.2e} ({row['elapsed_s']:5.1f}s): "
                    f"Dp={row['Dp_max']:.5f} Dm={row['Dm_max']:.5f} M={row['M_max']:.5f} "
                    f"sym={row['sl_sym']:.5f} rw={row['sl_rw']:.5f} |dx|={max_ret:.2e} d_sr_n={d_sr_n:+.2e}",
                    flush=True,
                )
        results[tag] = {
            'sr_t': float(d2['sr_stk'] + d2['sr_sld']),
            'sr_sld': float(d2['sr_sld']),
            'sC_sld': float(d2['sigma_C_t_slide']),
            'dG_exact': float(d2['dG_exact']),
            'runs': rows,
        }
    out_p = os.path.join(out_dir, 'conv_loops_substep.json')
    with open(out_p, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_p}", flush=True)
    return out_p


def run_nolub_ablation(out_dir=HERE):
    """
    Control ablation with include_lub=False (Stokes drag only, N=64, 12-phase cycles):
    u_rate == 0 so sigma_res == sigma_C and virtual work == raw Irving-Kirkwood identically,
    isolating Theorem 3a (near-yield sticking overlap) from Theorems 3b-3c (lubrication recoil
    and tangential projection amplification).
    """
    def _rms(a):
        return float(np.sqrt(np.mean(np.asarray(a, dtype=float) ** 2)))

    sg = np.geomspace(SHARED_PARAMS['s_min'], SHARED_PARAMS['s_max'], SHARED_PARAMS['n_s'])
    out = {}
    for tag, phi, g0, om in [('nolub_p80', 0.80, 0.05, 0.1), ('nolub_p86', 0.86, 0.05, 1.0)]:
        t0 = time.time()
        sim = FastSuspension2D(N=64, phi=phi, mu=0.5, k_n=1000.0, delta_r=1e-2, include_lub=False, seed=42)
        n_steps = 120
        dt = (2.0 * np.pi / om) / n_steps
        for k in range(2 * n_steps):
            sim.step(g0 * om * np.cos(om * (k + 0.5) * dt), dt)
        sl_s, sl_r, el_s, el_r, gt_sr, gt_Cel, gt_Csl, M_arr, gt_t = [], [], [], [], [], [], [], [], []
        max_vw_ik = 0.0
        for m in range(12):
            if m > 0:
                base = 2 * n_steps + (m - 1) * 10
                for j in range(10):
                    sim.step(g0 * om * np.cos(om * (base + j + 0.5) * dt), dt)
            sgn_p = _phase_sgn_prior(m)
            gd = 0.0 if m in (3, 9) else float(g0 * om * np.cos(om * (2 * n_steps + m * 10) * dt))
            st = sim.copy_state()
            d = sim.solve_instantaneous(gd, return_details=True, sgn_dir=sgn_p)
            max_vw_ik = max(max_vw_ik, abs(d['sr_sld'] - d['sigma_C_t_slide']), abs(d['sigma_res'] - d['sigma_C']))
            _, Dp, Dm, dG0, sgn = twin_minor_loops(
                sim, st, gd if abs(gd) > 1e-12 else sgn_p, sg, 1e4 * sim.k_n, ds_sub=1.5e-3, integrator='midpoint'
            )
            rs = solve_rjtml_nnls(sg, Dp, Dm, dG0, sgn, lam_reg=1e-2, penalty='yield_sym')
            rr = solve_rjtml_nnls(sg, Dp, Dm, dG0, sgn, lam_reg=1e-2, penalty='r_weighted')
            sl_s.append(rs['sr_sld_hat']); sl_r.append(rr['sr_sld_hat'])
            el_s.append(d['sigma_res'] - rs['sr_sld_hat']); el_r.append(d['sigma_res'] - rr['sr_sld_hat'])
            gt_sr.append(d['sigma_res'])
            gt_Cel.append(d['sigma_C_n'] + d['sigma_C_t_stick'])
            gt_Csl.append(d['sigma_C_t_slide'])
            M_arr.append(sgn * 0.5 * (Dp[-1] - Dm[-1]))
            gt_t.append(d['sigma_C_t_stick'] + d['sigma_C_t_slide'])
        sl_s, sl_r, el_s, el_r = map(np.array, [sl_s, sl_r, el_s, el_r])
        gt_sr, gt_Cel, gt_Csl, M_arr, gt_t = map(np.array, [gt_sr, gt_Cel, gt_Csl, M_arr, gt_t])
        rec = {
            'N': 64, 'phi': phi, 'g0': g0, 'om': om, 'include_lub': False, 'ds_sub': 1.5e-3, 'integrator': 'midpoint',
            'elapsed_s': round(time.time() - t0, 1),
            'max_vw_ik_diff': float(max_vw_ik),
            'M_to_sCt_corr': float(np.corrcoef(M_arr, gt_t)[0, 1]),
            'M_to_sCt_err': _rms(M_arr - gt_t) / _rms(gt_t),
            'sl_sym_err': _rms(sl_s - gt_Csl) / _rms(gt_Csl),
            'sl_rw_err': _rms(sl_r - gt_Csl) / _rms(gt_Csl),
            'sl_zero_err': 1.0,
            'el_sym_err': _rms(el_s - gt_Cel) / _rms(gt_Cel),
            'el_rw_err': _rms(el_r - gt_Cel) / _rms(gt_Cel),
            'el_zero_err': _rms(gt_sr - gt_Cel) / _rms(gt_Cel),
        }
        out[tag] = rec
        print(
            f"  [ablation {tag}] ({rec['elapsed_s']}s) max|VW-IK|={max_vw_ik:.2e} "
            f"| sl(sym/rw/0)={rec['sl_sym_err']:.3f}/{rec['sl_rw_err']:.3f}/1.000 "
            f"| el(sym/rw/0)={rec['el_sym_err']:.3f}/{rec['el_rw_err']:.3f}/{rec['el_zero_err']:.3f}",
            flush=True,
        )
    out_p = os.path.join(out_dir, 'ablation_nolub.json')
    with open(out_p, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_p}", flush=True)
    return out_p


def main():
    ap = argparse.ArgumentParser(description='Generate PC-007917 loops_*.npz datasets.')
    ap.add_argument('--regimes', nargs='+', default=['all'],
                    help='Regime tags to run, or "all".')
    ap.add_argument('--ds-sub', type=float, default=1.5e-3,
                    help='Loop substep size in strain units (default: 1.5e-3).')
    ap.add_argument('--integrator', choices=['midpoint', 'euler'], default='midpoint',
                    help='Loop step integrator (default: midpoint).')
    ap.add_argument('--out-dir', default=HERE,
                    help='Output directory (default: script directory).')
    ap.add_argument('--conv-check', action='store_true',
                    help='Run Euler vs Midpoint substep convergence table across all 6 regimes.')
    ap.add_argument('--nolub-ablation', action='store_true',
                    help='Run 12-phase Stokes-drag-only (include_lub=False) control ablation.')
    args = ap.parse_args()

    if args.conv_check:
        run_substep_convergence_check(out_dir=args.out_dir)
        return
    if args.nolub_ablation:
        run_nolub_ablation(out_dir=args.out_dir)
        return

    tags = list(REGIMES.keys()) if 'all' in args.regimes else args.regimes
    for tag in tags:
        if tag not in REGIMES:
            raise SystemExit(f"Unknown regime {tag!r}; choose from {list(REGIMES.keys())}")
        generate_regime(tag, ds_sub=args.ds_sub, integrator=args.integrator, out_dir=args.out_dir)


if __name__ == '__main__':
    main()
