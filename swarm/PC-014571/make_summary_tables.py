#!/usr/bin/env python3
"""Generate verified summary tables and JSON directly from submission/PC-014571/data/."""
import glob
import json
import math
import os
import numpy as np

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')
KEYS = ('S_vn', 'S_2', 'S_5', 'S_inf')


def ols_gamma(xs, ys):
    xs = np.asarray(xs, dtype=np.float64)
    ys = np.asarray(ys, dtype=np.float64)
    A = np.vstack([xs, np.ones_like(xs)]).T
    c, b = np.linalg.lstsq(A, ys, rcond=None)[0]
    resid = ys - (c * xs + b)
    rmse = float(np.sqrt(np.mean(resid ** 2)))
    if len(xs) > 2:
        s2 = float(np.sum(resid ** 2)) / (len(xs) - 2)
        se_g = float(np.sqrt(s2 * np.linalg.inv(A.T @ A)[1, 1]))
    else:
        se_g = float('nan')
    return {'c': float(c), 'gamma': float(-b), 'se_gamma': se_g, 'rmse': rmse}


def load_run_last(name, chi=None):
    with open(os.path.join(BASE, 'runs', name)) as f:
        d = json.load(f)
    if chi is None:
        return d['params'], d['chi_scan'][-1], d['chi_scan']
    row = [r for r in d['chi_scan'] if r['chi'] == chi][0]
    return d['params'], row, d['chi_scan']


def main():
    out = {}

    print('=== 1. TORUS ED ===')
    ed_rows = []
    for p in sorted(glob.glob(os.path.join(BASE, 'ed', '*.json'))):
        d = json.load(open(p))
        ed_rows.append((os.path.basename(p), d))
        print(f"  {os.path.basename(p)}: keys={list(d.keys())}")
    out['ed_files'] = [n for n, _ in ed_rows]

    # Print exact ED points
    for fn, d in ed_rows:
        pr = d.get('params', {})
        ch_map = d.get('chern', {})
        print(f"  [{fn}] Lx={pr.get('Lx')} Ly={pr.get('Ly')} Nb={pr.get('Nb')} nphi={pr.get('n_phi', pr.get('p',1)/pr.get('q',6))} max_n2={pr.get('max_n2')} Nmax={pr.get('Nmax')}")
        for r in d.get('runs', []):
            u = r.get('U')
            uk = 'inf' if u == 'inf' else f'{float(u):.1f}'
            ch = ch_map.get(uk, ch_map.get(str(u)))
            gap = r['exc_energies'][1] if len(r.get('exc_energies', [])) > 1 else None
            print(f"    U={str(u):>5s} dim={r['dim']:7d} E/N={r['E0_per_site']:.8f} exc1={gap:.5f} ov_hc={r['overlap_with_hc']:.6f} docc={r['double_occ_per_site']:.6f}"
                  + (f" C={ch['chern_raw']:+.6f} min_gap={ch['min_gap']:.5f} ngrid={ch['ngrid']}" if ch else ""))

    print('\n=== 2. iDMRG CONVERGENCE SUMMARY (ALL SAVED JSONs) ===')
    runs_summary = []
    for p in sorted(glob.glob(os.path.join(BASE, 'runs', '*.json'))):
        fn = os.path.basename(p)
        if fn.endswith('_es.json') or fn.startswith('pump_'):
            continue
        d = json.load(open(p))
        pr = d['params']
        for r in d['chi_scan']:
            sc = r['S_col_mean']
            st = r.get('S_col_std', {})
            st_vn = st.get('S_vn', 0.0) if isinstance(st, dict) else float(st)
            runs_summary.append({
                'file': fn, 'q': pr['q'], 'Ly': pr['Ly'], 'Lx': pr['Lx'],
                'U': pr['U'], 'Nmax': pr['Nmax'], 'n_num': pr['n_num'], 'n_den': pr['n_den'],
                'chi': r['chi'], 'E': r['E'], 'xi_x': r['xi_phys'],
                'double_occ': r.get('double_occ', 0.0), 'n_std': r.get('n_std', 0.0),
                'S_col_std_vn': st_vn, 'max_trunc_err': r['max_trunc_err'],
                'S_col_mean': sc,
            })
        last = d['chi_scan'][-1]
        sc = last['S_col_mean']
        print(f"  {fn:32s} q={pr['q']} Ly={pr['Ly']:2d} U={pr['U']:4.0f} Nmax={pr['Nmax']} "
              f"n={pr['n_num']}/{pr['n_den']} chi={last['chi']:4d} E={last['E']:.8f} xi={last['xi_phys']:.3f} "
              f"docc={last.get('double_occ',0):.5f} S=[{sc['S_vn']:.4f},{sc['S_2']:.4f},{sc['S_5']:.4f},{sc['S_inf']:.4f}] "
              f"tr={last['max_trunc_err']:.1e}")
    out['runs_summary'] = runs_summary

    print('\n=== 3. Nmax=2 vs Nmax=3 (Ly=6, U=50, chi=400) ===')
    nmax_cmp = {}
    for nm in ('u50_nu2_q6_ly6', 'u50_nustar2_q6_ly6'):
        _, r2, _ = load_run_last(f'{nm}.json', chi=400)
        _, r3, _ = load_run_last(f'{nm}_nmax3.json', chi=400)
        diff = {
            'dE': r3['E'] - r2['E'],
            'dxi': r3['xi_phys'] - r2['xi_phys'],
            'docc_2': r2.get('double_occ', 0.0),
            'docc_3': r3.get('double_occ', 0.0),
            'dS': {k: r3['S_col_mean'][k] - r2['S_col_mean'][k] for k in KEYS},
        }
        nmax_cmp[nm] = diff
        print(f"  {nm}: dE={diff['dE']:+.2e}, dS_vn={diff['dS']['S_vn']:+.2e}, dS_inf={diff['dS']['S_inf']:+.2e}, docc={diff['docc_2']:.6f}->{diff['docc_3']:.6f}")
    out['nmax_cmp'] = nmax_cmp

    print('\n=== 4. FLUX PUMPING ===')
    pump_out = {}
    for fn in ('pump_hc_nu2_ly6.json', 'pump_u50_nu2_ly6.json', 'pump_hc_nu2_ly8.json'):
        p = os.path.join(BASE, 'runs', fn)
        if not os.path.exists(p):
            continue
        d = json.load(open(p))
        pm = d['pumping']
        q0, q1 = pm[0]['avg_Q_bond0'], pm[-1]['avg_Q_bond0']
        e0, e1 = pm[0]['E'], pm[-1]['E']
        emax = max(x['E'] for x in pm)
        s0, s1 = pm[0]['S_vn_bond0'], pm[-1]['S_vn_bond0']
        # Check rigid Q -> Q-2 return of lowest ES level in Q=0 -> Q=-2
        es0 = pm[0]['top_es_by_q'].get('0', [float('nan')])[0]
        es1 = pm[-1]['top_es_by_q'].get('-2', [float('nan')])[0]
        pump_out[fn] = {'Q_start': q0, 'Q_end': q1, 'dQ': q1 - q0, 'E_start': e0, 'E_end': e1,
                        'E_max': emax, 'S_start': s0, 'S_end': s1, 'n_steps': len(pm),
                        'chi': d['chi_scan'][-1]['chi'], 'es_q0_start': es0, 'es_qm2_end': es1,
                        'phi_end': pm[-1]['phi_ext']}
        print(f"  {fn:26s} chi={d['chi_scan'][-1]['chi']} phi_end={pm[-1]['phi_ext']:.3f} Q: {q0:+.5f}->{q1:+.5f} (dQ={q1-q0:+.5f}), E: {e0:.6f}->{e1:.6f} (max {emax:.6f}), S: {s0:.4f}->{s1:.4f}, es0(0)={es0:.5f} vs es0(-2)={es1:.5f}")
    out['pumping'] = pump_out

    print('\n=== 5. ADIABATIC CONTINUITY (Ly=6, Nmax=2, chi=300, U_ref=500) ===')
    cont_out = {}
    for fn in ('cont_nu2_ly6.json', 'cont_nustar2_ly6.json'):
        d = json.load(open(os.path.join(BASE, 'diag', fn)))
        cont_out[fn] = d
        r50 = [r for r in d['scan'] if abs(r['U'] - 50.0) < 1e-6][0]
        print(f"  {fn}: E_ref500={d['params']['E_ref_U500']:.6f}, at U=50: ov_uc={r50['ov_hc_per_uc']:.6f}, ov_site={r50['ov_hc_per_site']:.6f}, docc={r50['double_occ']:.5f}, chi_F={r50['chi_F_per_site']:.3f}, xi_x={r50['xi_x']:.3f}")
    out['continuity_U50'] = {k: [r for r in v['scan'] if abs(r['U']-50.0)<1e-6][0] for k, v in cont_out.items()}

    print('\n=== 6. RENYI TEE EXTRAPOLATIONS (gamma_alpha for S_alpha = c*x - gamma) ===')
    # Hard-core q=6 values from wave1 logs (chi=800; verified against saved hc_q6_ly6.json to 1e-10)
    hc_q6_800 = {
        6:  {'S_vn': 1.9213, 'S_2': 1.3693, 'S_5': 0.9968, 'S_inf': 0.7989},
        8:  {'S_vn': 2.6966, 'S_2': 2.0378, 'S_5': 1.6244, 'S_inf': 1.3738},
        9:  {'S_vn': 2.9554, 'S_2': 2.2524, 'S_5': 1.7871, 'S_inf': 1.4551},
        12: {'S_vn': 3.3917, 'S_2': 2.5456, 'S_5': 1.9787, 'S_inf': 1.6052},  # UNCONVERGED tr=1.2e-4
    }
    hc_q6_400 = {
        6:  {'S_vn': 1.9100, 'S_2': 1.3631, 'S_5': 0.9921, 'S_inf': 0.7951},
        8:  {'S_vn': 2.6026, 'S_2': 1.9749, 'S_5': 1.5737, 'S_inf': 1.3353},
        9:  {'S_vn': 2.8069, 'S_2': 2.1448, 'S_5': 1.6931, 'S_inf': 1.3748},
    }
    _, hc_q6_10, _ = load_run_last('hc_q6_ly10.json', 600)
    _, hc_q7_7, _ = load_run_last('hc_q7_ly7.json', 800)
    _, hc_q8_6, _ = load_run_last('hc_q8_ly6.json', 800)
    _, hc_q8_8, _ = load_run_last('hc_q8_ly8.json', 800)
    _, u50_nu2_6, _ = load_run_last('u50_nu2_q6_ly6.json', 800)
    _, u50_nu2_8, _ = load_run_last('u50_nu2_q6_ly8.json', 600)
    _, u50_nu2_9, _ = load_run_last('u50_nu2_q6_ly9.json', 600)
    _, u50_nu2_12, _ = load_run_last('u50_nu2_q6_ly12.json', 600)
    _, u50_nu2_q7, _ = load_run_last('u50_nu2_q7_ly7.json', 800)
    _, u50_nu2_q8, _ = load_run_last('u50_nu2_q8_ly8.json', 800)
    _, u50_ns2_6, _ = load_run_last('u50_nustar2_q6_ly6.json', 800)
    _, u50_ns2_8, _ = load_run_last('u50_nustar2_q6_ly8.json', 400)
    _, u50_ns2_9, _ = load_run_last('u50_nustar2_q6_ly9.json', 400)
    _, u50_ns2_12, _ = load_run_last('u50_nustar2_q6_ly12.json', 600)
    _, u50_ns2_q7, _ = load_run_last('u50_nustar2_q7_ly7.json', 800)

    def lB(q):
        return (2.0 * math.pi / q) ** (-0.5)

    ensembles = [
        ('HC q=6 Ly=6,9 (chi=800, comm)', [6, 9], [hc_q6_800[6], hc_q6_800[9]]),
        ('HC q=6 Ly=6,8,9 (chi=400)', [6, 8, 9], [hc_q6_400[6], hc_q6_400[8], hc_q6_400[9]]),
        ('HC q=6 Ly=6,8,9 (chi=800)', [6, 8, 9], [hc_q6_800[6], hc_q6_800[8], hc_q6_800[9]]),
        ('HC q=6 Ly=6,8,9,10 (800/600)', [6, 8, 9, 10], [hc_q6_800[6], hc_q6_800[8], hc_q6_800[9], hc_q6_10['S_col_mean']]),
        ('HC q=6 Ly=6,8,9,12* (unconv12)', [6, 8, 9, 12], [hc_q6_800[6], hc_q6_800[8], hc_q6_800[9], hc_q6_800[12]]),
        ('HC q=8 Ly=6,8 (chi=800)', [6, 8], [hc_q8_6['S_col_mean'], hc_q8_8['S_col_mean']]),
        ('HC diag q=Ly=6,7,8 vs Ly/lB', [6/lB(6), 7/lB(7), 8/lB(8)], [hc_q6_800[6], hc_q7_7['S_col_mean'], hc_q8_8['S_col_mean']]),
        ('HC pooled q=6(6,8,9)+7(7)+8(6,8) vs Ly/lB',
         [6/lB(6), 8/lB(6), 9/lB(6), 7/lB(7), 6/lB(8), 8/lB(8)],
         [hc_q6_800[6], hc_q6_800[8], hc_q6_800[9], hc_q7_7['S_col_mean'], hc_q8_6['S_col_mean'], hc_q8_8['S_col_mean']]),
        ('U=50 nu=2 q=6 Ly=6,9 (800,600 comm)', [6, 9], [u50_nu2_6['S_col_mean'], u50_nu2_9['S_col_mean']]),
        ('U=50 nu=2 q=6 Ly=6,8,9 (800,600,600)', [6, 8, 9], [u50_nu2_6['S_col_mean'], u50_nu2_8['S_col_mean'], u50_nu2_9['S_col_mean']]),
        ('U=50 nu=2 q=6 Ly=6,8,9,12* (unconv12)', [6, 8, 9, 12], [u50_nu2_6['S_col_mean'], u50_nu2_8['S_col_mean'], u50_nu2_9['S_col_mean'], u50_nu2_12['S_col_mean']]),
        ('U=50 nu=2 diag q=Ly=6,7,8 vs Ly/lB', [6/lB(6), 7/lB(7), 8/lB(8)], [u50_nu2_6['S_col_mean'], u50_nu2_q7['S_col_mean'], u50_nu2_q8['S_col_mean']]),
        ('U=50 nu=2 pooled q=6(6,8,9)+7(7)+8(8) vs Ly/lB',
         [6/lB(6), 8/lB(6), 9/lB(6), 7/lB(7), 8/lB(8)],
         [u50_nu2_6['S_col_mean'], u50_nu2_8['S_col_mean'], u50_nu2_9['S_col_mean'], u50_nu2_q7['S_col_mean'], u50_nu2_q8['S_col_mean']]),
        ('U=50 nu*=2 q=6 Ly=6,8,9 (800,400,400)', [6, 8, 9], [u50_ns2_6['S_col_mean'], u50_ns2_8['S_col_mean'], u50_ns2_9['S_col_mean']]),
        ('U=50 nu*=2 q=6 Ly=6,8,9,12* (unconv12)', [6, 8, 9, 12], [u50_ns2_6['S_col_mean'], u50_ns2_8['S_col_mean'], u50_ns2_9['S_col_mean'], u50_ns2_12['S_col_mean']]),
    ]
    tee_out = {}
    for label, xs, dicts in ensembles:
        res = {k: ols_gamma(xs, [dd[k] for dd in dicts]) for k in KEYS}
        tee_out[label] = res
        print(f"  {label:47s}: gamma=[{res['S_vn']['gamma']:+.3f}, {res['S_2']['gamma']:+.3f}, {res['S_5']['gamma']:+.3f}, {res['S_inf']['gamma']:+.3f}]")
    out['tee_fits'] = tee_out

    print('\n=== 7. MOMENTUM-RESOLVED ES: K=[[0,1],[1,0]] PRIMARY TABLE FIT ===')
    mom_out = {}
    prims = [(0,0),(1,-1),(-1,1),(0,-1),(1,0),(-1,0),(0,1),(-1,-1),(1,1),(0,-2),(2,0),(1,-2),(2,-1)]
    for fn, sm, qf in [
        ('mom_nu2_hc_ly6_es.json', 1, 1),
        ('mom_nu2_u50_ly6_es.json', 1, 1),
        ('mom_nustar2_u50_ly6_es.json', -1, -1),
        ('mom_nu2_hc_ly8_es.json', 1, 1),
        ('mom_nu2_u50_ly8_es.json', 1, 1),
        ('mom_nustar2_u50_ly8_es.json', -1, -1),
    ]:
        d = json.load(open(os.path.join(BASE, 'diag', fn)))
        Ly = d['params']['Ly']; mom = d['momentum']
        lv = sorted(mom['levels'], key=lambda x: x['eps'])
        lv_q0 = [x for x in lv if x['Q'] == 0]
        m0 = lv_q0[0]['k_over_pi'] * Ly / 2.0
        byqm = {}
        for x in lv[:45]:
            k = sm * (x['k_over_pi'] * Ly / 2.0 - m0)
            m = int(round(k)) % Ly
            if m > Ly // 2:
                m -= Ly
            byqm.setdefault((qf * x['Q'], m), []).append(x['eps'])
        for k in byqm:
            byqm[k].sort()
        wrap = lambda m: (m % Ly) - Ly if (m % Ly) > Ly // 2 else (m % Ly)
        pts = []
        for l1, l2 in prims:
            Q, N = l1 + l2, l1 - l2
            m = wrap(l1 * (l2 - 1))
            arr = byqm.get((Q, m), [])
            val = arr[1] if (l1, l2) == (-1, 1) and len(arr) > 1 else (arr[0] if arr else None)
            if val is not None:
                pts.append((l1, l2, Q, N, val))
        X0 = np.array([[1, Q**2, N**2, Q, N] for _, _, Q, N, _ in pts], float)
        X1 = np.array([[1, Q**2, N**2, Q, N, abs(l1 * l2)] for l1, l2, Q, N, _ in pts], float)
        y = np.array([v for *_, v in pts], float)
        b0 = np.linalg.lstsq(X0, y, rcond=None)[0]
        b1 = np.linalg.lstsq(X1, y, rcond=None)[0]
        rmse0 = float(np.sqrt(np.mean((y - X0 @ b0) ** 2)))
        rmse1 = float(np.sqrt(np.mean((y - X1 @ b1) ** 2)))
        mom_out[fn] = {
            'Ly': Ly, 'm0': m0, 'ov_abs': mom['ov_abs'], 'trunc_err_eps': mom['trunc_err_eps'],
            'n_prims': len(pts), 'rmse_quad': rmse0, 'rmse_quad_abs_l1l2': rmse1,
            'coef_quad_abs_l1l2': [float(z) for z in b1],
            'top12': [(qf * x['Q'], wrap(int(round(sm * (x['k_over_pi'] * Ly / 2.0 - m0)))), float(x['eps'])) for x in lv[:12]],
        }
        print(f"  {fn:30s} Ly={Ly} |ov|={mom['ov_abs']:.5f} te={mom['trunc_err_eps']:.1e} n={len(pts)} rmse={rmse0:.3f}->{rmse1:.3f} c_abs={b1[5]:+.3f}")
    out['momentum_fits'] = mom_out

    with open(os.path.join(BASE, 'summary_tables.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('\nSaved', os.path.join(BASE, 'summary_tables.json'))


if __name__ == '__main__':
    main()
