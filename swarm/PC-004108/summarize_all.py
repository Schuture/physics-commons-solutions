#!/usr/bin/env python3
"""Reconstruct the PC-004108 tables from the saved NPT and TI block means.

Run with no arguments to read runs/ and print. Use --write FILE to create
a summary, --check FILE to compare with a previously generated one.
"""
import argparse
import json
import math
from pathlib import Path
import numpy as np
from structure import shell, log_shape_change

HERE = Path(__file__).resolve().parent
INPUT = dict(q_r5=('q', 5, 14), q_r0=('q', 0, 26), st_r0=('st', 0, 50))
M = 12.0 + 4 * 1.007825032
HB = 24.253350089
B = HB / ((8/3) * 1.007825032 * 1.09**2)


def require(test, message):
    if not test:
        raise ValueError(message)


def close(x, y, tolerance=1.e-8):
    np.testing.assert_allclose(x, y, rtol=0, atol=tolerance, equal_nan=False)


def read(path):
    with open(path) as f:
        return json.load(f)


def repeat_input(d, name):
    """Independent tiling of each original cell, checking its actual id."""
    key = next((k for k in INPUT if name.endswith(k)), None)
    if key is None:
        return
    kind, rank, cid = INPUT[key]
    c = read(HERE / f'csp_opls06_50K_{kind}.json')['candidates'][rank]
    require(c['id'] == cid and d['label'] == f"csp_rank{rank}_id{cid}_Z{c['Z']}", 'wrong input')
    h = np.array(c['cell'])
    n = np.ceil(10.6*np.linalg.norm(np.linalg.inv(h), axis=0)).astype(int)
    while np.prod(n)*c['Z'] < 32:
        n[np.argmin(n/np.linalg.norm(np.linalg.inv(h), axis=0))] += 1
    center = np.vstack([np.array(c['cent']) + t @ h for t in np.ndindex(*n)])
    close(d['input_cell'], np.diag(n) @ h)
    close(d['input_centers'], center)
    require(len(center) == d['N'], 'bad supercell size')
    return h, np.array(c['cent']), n


def geometry(blocks):
    """Independent reconstruction of the NPT to TI handoff."""
    h = np.mean([b['cell'] for b in blocks], axis=0)
    f = np.mean([b['frac'] for b in blocks], axis=0)
    v = np.mean([b['V_pm'] for b in blocks])
    h *= np.cbrt(v * len(f)/np.linalg.det(h))
    return h, f @ h, float(v)


def batch_se(x, size):
    """Standard error of the mean over nonoverlapping groups of equal size."""
    if len(x) < 2*size or len(x) % size:
        return None
    z = np.asarray(x).reshape(-1, size).mean(axis=1)
    return float(z.std(ddof=1) / math.sqrt(len(z)))


def analyze(d, name):
    # Check the actual sampled geometry, not just a reported volume.
    repeat_input(d, name)
    n, t, p = d['N'], d['T'], d['P']
    blocks = d['cell_blocks']
    h, centers, v = geometry(blocks)
    close(d['ti_cell'], h)
    close(d['ti_centers'], centers)
    close(np.linalg.det(d['ti_cell'])/n, d['V_pm'])
    close(d['V_pm'], v)
    close(np.mean(d['L_sites']), d['L_mean'], .000051)
    close(np.mean([b['U_pm'] for b in blocks]), d['U_pm'], .000051)
    h0 = np.array(d['input_cell'])
    start = np.array(d['input_centers'])
    require(start.shape == (n, 3) and len(d['L_sites']) == n, 'wrong number of molecules')
    # Drift subtraction fixes the mean fractional position in every block.
    f0 = start.mean(axis=0) @ np.linalg.inv(h0)
    fs = np.asarray([b['frac'] for b in blocks])
    require(fs.shape == (len(blocks), n, 3), 'bad centroid record')
    close(fs.mean(axis=1), np.tile(f0, (len(blocks), 1)))
    counts = np.asarray([d['prod_shape_acc'], d['prod_shape_att']])
    require(counts.shape == (2, 5) and (counts >= 0).all() and
            (counts[0] <= counts[1]).all(), 'bad shape counts')
    change = log_shape_change(h0, h)
    if d['strain']:
        require(sum(d['prod_shape_att']) == d['npt_prod'], 'missing strain attempts')
        require(change > 1e-7, 'TI silently retained input shape')
    else:
        require(not counts.any(), 'shape trials at fixed shape')
        close(change, 0.)
    stats = dict(input_shell=shell(h0, start), final_shell=shell(h, centers),
                 shell_115=shell(h, centers, 1.15), shell_125=shell(h, centers, 1.25),
                 max_abs_log_shape=change,
                 rms_nonaffine_A=float(np.sqrt(((centers-np.linalg.solve(h0.T, start.T).T @ h)**2).sum()/n)),
                 shape_accepts=d['prod_shape_acc'], shape_attempts=d['prod_shape_att'])
    half = len(blocks)//2
    if half:
        ha, xa, va = geometry(blocks[:half])
        hb, xb, vb = geometry(blocks[half:])
        stats.update(first=shell(ha, xa), last=shell(hb, xb),
                     half_shape=log_shape_change(ha, hb), half_delta_V=vb-va,
                     half_rms_nonaffine_A=float(np.sqrt(((xb-xa @ np.linalg.solve(ha, hb))**2).sum()/n)))
    if d.get('mode') == 'npt':
        return stats
    # This analysis is for the free, distinguishable rotor reference.
    require(d['spin_mode'] == 0 and d['k_rot'] == 0 and d['P_GPa'] == 0, 'reference mismatch')
    z = sum((2*j+1)**2*math.exp(-B*j*(j+1)/t) for j in range(128))
    frot = -t*math.log(z)
    freq2 = 2*HB*d['kE']/M
    f1d = .5*t*sum(math.log(freq2/(p*t)**2 + 4*math.sin(math.pi*i/p)**2) for i in range(p))
    thermal2 = 4*math.pi*HB/(M*t)
    ref = 3*f1d + frot
    cm = (-3*f1d + 1.5*t*math.log(thermal2/n) - t*math.log(v))/n
    close([frot, f1d, ref, cm], [d['Frot'], d['F1d'], d['F_ref'], d['CM_corr']])
    x, w = np.polynomial.legendre.leggauss(d['n_lam'])
    u = (x+1)/2
    w = 1.5*w*u**2
    close(u**3, d['lambda'], 2e-12)
    close(w, d['weight'], 2e-12)
    du = np.asarray(d['dU_blocks'])
    require(du.shape == (d['n_lam'], d['ti_blocks']) and np.isfinite(du).all(), 'bad TI series')
    ti = w @ du
    f = ref + cm + ti.mean()
    f_pfv = f + t*(1.5*math.log(n)+math.log(v))/n
    raw_se = float(np.linalg.norm(w*du.std(axis=1, ddof=1))/math.sqrt(len(ti)))
    close([ti.mean(), f], [d['TI_int'], d['F_pm']])
    close([raw_se, f], [d['F_se'], d['G_pm']], .000051)
    cnt = np.array(d['hist_all_counts'])
    require(len(cnt) == 40 and cnt.sum() == len(blocks)*math.ceil((d['npt_prod']//len(blocks))/5)*n*p,
            'incomplete histogram')
    fields = ['N', 'T', 'P', 'P_GPa', 'label', 'seed', 'qH', 'rc', 'strain', 'npt_eq', 'npt_prod',
              'n_lam', 'ti_eq', 'ti_blocks', 'ti_bs', 'L_mean', 'L_min', 'L_max', 'sig_tr',
              'rot_spread', 'U_pm', 'P_inst_GPa', 'max_tau', 'swap_attempts', 'swap_accepts']
    stats.update({k: d[k] for k in fields})
    stats.update(F_pm=float(f), f_PFV=float(f_pfv), V_pm=v, TI_int=float(ti.mean()), F_ref=ref,
                 CM_corr=cm, F_se_naive=raw_se, F_se_joint=batch_se(ti, 1),
                 se_pairs=batch_se(ti, 2), se_groups4=batch_se(ti, 4),
                 TI_half_delta=float(ti[len(ti)//2:].mean()-ti[:len(ti)//2].mean()),
                 prob_neg=float(cnt[:20].sum()/cnt.sum()), L_site_max=max(d['L_sites']))
    return stats


def check_suite(folder, smoke=False):
    """Match the protocols in section 4 to each raw output, including controls."""
    # name -> (seed, N, shape, NPT warm-up, NPT prod, TI warm-up, TI blocks)
    expected = {
        'fm3m': (2305, 32, 0, 1000, 1400, 160, 20),
        'flex_fm3m': (2301, 32, 1, 1800, 1400, 160, 20),
        'q_r5': (2302, 36, 1, 1800, 1400, 160, 20),
        'repeat_q_r5': (4302, 36, 1, 1800, 1400, 160, 20),
        'q_r0': (2303, 48, 1, 1400, 1400, 120, 12),
        'st_r0': (2304, 72, 1, 1400, 1400, 120, 12),
        'fixed_q_r5': (3302, 36, 0, 120, 200, 100, 12),
        'fixed_q_r0': (3303, 48, 0, 120, 200, 100, 12),
        'fixed_st_r0': (3304, 72, 0, 120, 200, 100, 12)
    }
    keys = ('seed','N','strain','npt_eq','npt_prod','ti_eq','ti_blocks')
    p, nodes, size = (2, 4, 4) if smoke else (8, 10, 20)
    for name, params in expected.items():
        d = read(folder/(name+'.json'))
        if smoke:
            params = params[:3] + (12, 40, 4, 8)
        require(tuple(d[k] for k in keys) == params, f'{name} protocol mismatch')
        for k, target in dict(P=p, T=50, P_GPa=0, qH=.060, rc=10.5, kE=700, k_rot=0,
                              spin_mode=0, fix_vol=0, dstr=.045, ti_bs=size, n_lam=nodes).items():
            require(d[k] == target, f'{name} wrong {k}')
        require(len(d['cell_blocks']) == 20, f'{name} cell block count')
        if d['strain'] and not smoke:
            require(min(d['prod_shape_acc']) > 0, f'{name} unsampled strain component')
        if name.endswith('fm3m'):
            close(d['input_cell'], np.eye(3)*2*np.cbrt(4*48.5))
            require(shell(d['input_cell'], d['input_centers'])['fcc']==32,
                    'bad FCC reference start')
        attempts = np.array(d['swap_attempts'])
        swaps = np.array(d['swap_accepts'])
        # Both warm-up and production start their alternating schedule at even edges.
        parity = np.arange(nodes-1) % 2
        attempts_per_edge = sum((n//4 + 1 - parity)//2 for n in
                                (d['ti_eq'], d['ti_blocks']*size))
        require(attempts.shape == swaps.shape == (nodes-1,) and
                np.all(attempts == attempts_per_edge) and np.all((0<=swaps) & (swaps<=attempts)),
                f'{name} inconsistent swap counts')
        require((folder/f'hist_50K_P{p}_{name}.dat').is_file(), f'missing histogram for {name}')
    print('Checked all', len(expected), 'protocols for', p, 'beads')


def report(folder):
    out = {}
    for path in sorted(folder.glob('*.json')):
        d = read(path)
        if 'cell_blocks' not in d:
            continue
        r = analyze(d, path.stem)
        if 'f_PFV' not in r:
            continue
        hist = path.with_name(f'hist_50K_P{r["P"]}_{path.stem}.dat')
        if hist.is_file():
            counts = np.array(d['hist_all_counts'])
            close(np.loadtxt(hist)[:, 2], counts/counts.sum(), 5.01e-7)
        out[path.stem] = r
    require(out, f'no TI records under {folder}')
    print('start         N   V/N    L     Pr-    shape%  half%   FCC HCP other    Q4    Q6'
          '      F/N     f_PFV    se1    se2    se4   halfTI')
    for name, r in out.items():
        def fmt(x):
            return f'{x:6.2f}' if x is not None else '     -'
        g = r['final_shell']
        print(f"{name:12s} {r['N']:2d} {r['V_pm']:6.2f} {r['L_mean']:5.3f} {r['prob_neg']:6.3f}"
              f" {100*r['max_abs_log_shape']:7.2f} {100*r['half_shape']:6.2f}  "
              f"{g['fcc']:3d} {g['hcp']:3d} {g['other']:3d}   {g['q4']:5.3f} {g['q6']:5.3f}"
              f" {r['F_pm']:9.2f} {r['f_PFV']:9.2f} {fmt(r['F_se_joint'])} {fmt(r['se_pairs'])}"
              f" {fmt(r['se_groups4'])} {r['TI_half_delta']:7.2f}")
    for name, r in out.items():
        base = 'fm3m'
        if base not in out or name == base:
            continue
        b = out[base]
        if not all(r[k] == b[k] for k in ('P', 'T', 'P_GPa', 'qH', 'rc')):
            continue
        if r['se_groups4'] is None or b['se_groups4'] is None:
            continue
        require(r['seed'] != b['seed'], 'expected independent seeds')
        r['delta_vs_fm3m'] = r['f_PFV'] - b['f_PFV']
        r['delta_se_groups4'] = math.hypot(r['se_groups4'], b['se_groups4'])
        r['delta_se_joint'] = math.hypot(r['F_se_joint'], b['F_se_joint'])
        print(f"{name} minus {base} = {r['delta_vs_fm3m']:+.3f} +/- {r['delta_se_groups4']:.3f} K"
              f" (single-block joint SE {r['delta_se_joint']:.3f})")
    b = out.get('flex_fm3m')
    if b:
        for name, r in out.items():
            if (name != 'flex_fm3m' and r['se_groups4'] is not None and
                b['se_groups4'] is not None and
                all(r[k] == b[k] for k in ('P', 'T', 'P_GPa', 'qH', 'rc'))):
                require(b['seed'] != r['seed'], 'expected independent seeds')
                r['delta_vs_flex'] = r['f_PFV'] - b['f_PFV']
                r['delta_flex_se_groups4'] = math.hypot(r['se_groups4'], b['se_groups4'])
    for tag in INPUT:
        fixed = out.get('fixed_'+tag)
        relaxed = out.get(tag)
        if fixed is None or relaxed is None:
            continue
        require(fixed['strain']==0 and relaxed['strain']==1 and
                fixed['seed']!=relaxed['seed'], 'control mismatch')
        require(all(fixed[k]==relaxed[k] for k in ('N','T','P','P_GPa','qH','rc','label','n_lam')),
                'comparison is not at like parameters')
        if fixed['se_groups4'] is None or relaxed['se_groups4'] is None:
            continue
        delta = fixed['f_PFV'] - relaxed['f_PFV']
        se = math.hypot(fixed['se_groups4'], relaxed['se_groups4'])
        relaxed['fixed_minus_flex'] = delta
        relaxed['fixed_minus_flex_se'] = se
        print(f"{tag}, fixed minus flexible = {delta:+.3f} +/- {se:.3f} K")
    return out


def compare(x, y):
    if isinstance(x, dict):
        require(x.keys() == y.keys(), 'mismatched summary keys')
        for k in x:
            compare(x[k], y[k])
    elif isinstance(x, list):
        close(x, y)
    elif isinstance(x, float):
        close(x, y)
    else:
        require(x == y, f'mismatch {x} != {y}')


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path, nargs='?', default=HERE/'runs')
    p.add_argument('--write', type=Path)
    p.add_argument('--check', type=Path)
    p.add_argument('--suite', choices=['smoke', 'production'], help='check the full set of protocols')
    args = p.parse_args()
    if args.suite:
        check_suite(args.directory, args.suite == 'smoke')
    out = report(args.directory)
    if args.check:
        compare(out, read(args.check))
        print('Summary verified')
    if args.write:
        args.write.write_text(json.dumps(out, indent=2, allow_nan=False, sort_keys=True)+'\n')
