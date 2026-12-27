"""Recompute the revision from the saved spectra. No C execution is needed here."""
import csv
import json
from collections import Counter
from functools import lru_cache

import numpy as np

from paths import DATA_DIR
from run_revision import records, key, LEVELS, shifts
from run_low_field import MILLI_AU, WAVELENGTHS

SIGMA_PHI = .10
VA = 51.422067
ORIGINAL_FILES = ('suite1a_phi0_fine', 'suite1b_phi45_fine', 'suite2_ablation_fine')
ADDED_FILE = 'suite1b_phi45_low_fine'
FIELDS = ('phi_deg', 'lam_nm', 'F0', 'eg0_ev', 'vsp_ev')
TAGS = ('MgO_phi0', 'MgO_phi45', 'ablation_Eg_d')


def load(name):
    return json.loads((DATA_DIR / (name + '.json')).read_text())


def dump(name, obj):
    (DATA_DIR / (name + '.json')).write_text(json.dumps(obj, indent=2, allow_nan=False) + '\n')


def write_csv(name, rows):
    with (DATA_DIR / (name + '.csv')).open('w', newline='') as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def weights(obs):
    """The observed A and B determine the cuts and weights once per spectrum."""
    A, B = obs[:, 1:3].T
    peak = B.max()
    ok = (B >= .001*peak) & (B/(A+1e-30) >= .05) & (peak > 0)
    w = 1/(SIGMA_PHI**2 * (1+(.03*peak/np.maximum(B, 1e-30))**2))
    return ok, w[ok]


def fit(obs, models, grid):
    """Circular loss on a uniform scissor grid in eV. Preserve exact zero loss.

    In the three-point interpolation and in the centered Fisher difference the
    step is the same. No interpolation between *field* samples is performed.
    """
    assert models.shape == (len(grid), len(obs))
    h = grid[1]-grid[0]
    i0 = int(np.argmin(abs(grid)))
    assert np.allclose(np.diff(grid), h, rtol=0, atol=1e-12) and grid[i0] == 0.
    mask, w = weights(obs)
    n = int(mask.sum())
    if n < 2:
        return dict(n=n, state='unresolved')
    pred = models[:, mask]
    delta = obs[mask, 3]-pred
    loss = 2*(1-np.cos(delta)) @ w
    grid_min = int(np.argmin(loss))
    deriv = np.angle(np.exp(1j*(pred[i0+1]-pred[i0-1])))/(2*h)
    info = np.dot(w, deriv**2)
    if not (np.isfinite(info) and info > 0):
        return dict(n=n, state='unresolved')
    sigma = float(1/np.sqrt(info))

    def vertex(i):
        dx = grid[i]
        if 0 < i < len(grid)-1 and loss[i] > 0.:
            a, b, c = loss[i-1:i+2]
            denom = a-2*b+c
            if denom > 1.e-12:
                dx += .5*h*(a-c)/denom
        return float(dx)

    # Compare the grid minimum with descent initialized at the known gap.
    loc = i0
    while True:
        nxt = loc
        for j in (loc-1, loc+1):
            if 0 <= j < len(grid) and loss[j] < loss[nxt]:
                nxt = j
        if nxt == loc:
            break
        loc = nxt
    bias = vertex(grid_min)
    edge = grid_min in (0, len(grid)-1)
    state = 'edge' if edge else ('fail' if abs(bias) > sigma else 'pass')
    return dict(n=n, state=state, dP=bias, sigma=sigma, z=abs(bias)/sigma,
                grid_dP=float(grid[grid_min]), loss=float(loss[grid_min]),
                local_grid_dP=float(grid[loc]), local_loss=float(loss[loc]),
                loss_at_truth=float(loss[i0]), slip=bool(abs(bias-vertex(loc)) > .15))


def old_fit(d, eg0):
    """Translate an archived fit, preserving its original labels, including edge hits."""
    n = d['n_harm']
    if not d.get('resolved'):
        return dict(n=n, state='unresolved')
    delta = d['P']-eg0
    s = d['sigma_F0']
    if s is None or not (np.isfinite(s) and s > 0):
        return dict(n=n, state='unresolved')
    return dict(n=n, state='fail' if abs(delta)>s else 'pass', dP=delta, sigma=s,
                z=abs(delta)/s, slip=d.get('phase_slip', False), loss=d['chi2_min'],
                interpolation_edge=d.get('fine_hit_edge', d.get('hit_edge', False)))


def archive():
    result = {}
    for fname, tag in zip((*ORIGINAL_FILES, ADDED_FILE), (*TAGS, 'MgO_phi45')):
        for r in load(fname):
            assert key(r) not in result
            result[key(r)] = dict(r, tag=tag, added=fname == ADDED_FILE)
    low = {(r['lam_nm'], r['F0']) for r in result.values() if r['added']}
    assert low == {(lam, i/1000) for lam in WAVELENGTHS for i in MILLI_AU}
    return result


@lru_cache(maxsize=None)
def kane_factor(u):
    # Smooth periodic integrand, midpoint quadrature of (2/pi) integral over [0,pi].
    tau = (np.arange(1024)+.5)*np.pi/1024
    return float(2*np.mean(np.cos(tau)**2 / (1+u*np.sin(tau)**2)**2.5))


def row(r, level, pop, ff, fu, fa, pi=None):
    s = ff.get('sigma')
    p = r['params']
    eg = r['eg0_ev']
    k_shift = eg*p['eta_R2']*kane_factor(4*p['xi_F']**2)/(1-(r['omega_ev']/eg)**2)
    state = ff['state']
    if fu['state'] == 'unresolved':
        state = 'unresolved'
    good = state in ('pass','fail')
    off = (good and eg/r['omega_ev'] >= 5.5 and pop < .25 and not ff.get('slip'))
    # Compare both full and Stark shifts against the same full-spectrum precision
    # as in the original deep_analysis.py. Also save each spectrum's own precision.
    return dict(level=level, tag=r['tag'], added=r['added'],
                phi_deg=int(r['phi_deg']), lam_nm=r['lam_nm'], F0=r['F0'], F_VA=r['F0']*VA,
                eg0_ev=eg, vsp_ev=r['vsp_ev'], photon_eV=r['omega_ev'], pop_end=pop,
                n_full=ff['n'], n_undr=fu['n'], n_ad=fa['n'],
                state=state, slip=ff.get('slip'), old_edge=ff.get('interpolation_edge'),
                selected=off, dP_eV=ff.get('dP'), sigma_eV=s, z=ff.get('z'),
                dP_grid_eV=ff.get('grid_dP'), loss_grid=ff.get('loss'),
                local_grid_eV=ff.get('local_grid_dP'), local_loss=ff.get('local_loss'),
                dP_undr_eV=fu.get('dP'), sigma_undr_eV=fu.get('sigma'), loss_undr=fu.get('loss'),
                dP_ad_eV=fa.get('dP'), sigma_ad_eV=fa.get('sigma'), ad_state=fa['state'],
                ad_slip=fa.get('slip') if level!='posted_method' else None,
                ad_grid_eV=fa.get('grid_dP'), ad_loss=fa.get('loss'),
                ad_local_grid_eV=fa.get('local_grid_dP'), ad_local_loss=fa.get('local_loss'),
                dP_inter_eV=pi.get('dP') if pi else None,
                dE_AS_eV=p['dE_AS_eff_ev'], chi_AS=p['chi_AS_eff'],
                Xi_AS=p['dE_AS_eff_ev']/s if s else None,
                Xi_Gamma=p['dE_AS0_ev']/s if s else None,
                Xi_Kane=k_shift/s if s else None,
                inv_sigma=1/s if s else None,
                inv_gamma=p['inv_gamma_K'], Bloch=p['F_bloch'],
                Up_Eg=.5*p['inv_gamma_K']**2)


def archived_rows(a):
    orig = []
    for r in a.values():
        ff, fu, fa = [old_fit(r['fit_'+name], r['eg0_ev']) for name in ('full','undr','adia')]
        orig.append(row(r, 'posted_method', r['pop_end'], ff, fu, fa))
    return orig


def evaluate(level, a):
    """Fit the stored spectra, including an independent dephasing stress test."""
    c = LEVELS[level]
    grid = shifts(c['step_meV'])
    rows, mismatch = [], []
    for setting, pop, obs, ph in records(level):
        r = a[key(setting)]
        assert r['added'] == setting['added']
        assert np.array_equal(obs[3, :, 3], ph[0, grid == 0][0])
        assert np.all(obs[:, :, 0] == np.arange(r['qmin'], r['qmax']+1, 2))
        for stride in ([1, 2] if level == 'fine' else [1]):
            tag = level if stride == 1 else 'fine_20meV'
            ff, fa, inter, fu = [fit(v, ph[0, ::stride], grid[::stride]) for v in obs]
            point = row(r, tag, pop, ff, fu, fa, inter)
            rows.append(point)
            if fu['state'] != 'unresolved':
                assert fu['loss'] == 0. and fu['dP'] == 0.
        if level == 'review':
            for j, t in enumerate(c['t2']):
                u = fit(obs[3], ph[j], grid)
                mismatch.append(dict(tag=r['tag'], added=r['added'],
                                     **{k:r[k] for k in FIELDS}, data_fs=2.0, template_fs=t,
                                     paired=(ff['n'] >= 2 and fu['n'] >= 2),
                                     n_undr=u['n'],
                                     state=u['state'], dP_eV=u.get('dP'), sigma_eV=u.get('sigma'),
                                     z=u.get('z'), loss_at_truth=u.get('loss_at_truth'),
                                     loss_grid=u.get('loss'), dP_grid_eV=u.get('grid_dP'),
                                     slip=u.get('slip')))
    assert len(rows) == len(a)*(2 if level == 'fine' else 1)
    return rows, mismatch


def roc(y, x):
    """Oriented ROC area, with half credit for ties. High scores predict failure."""
    y = np.asarray(y, bool)
    x = np.asarray(x, float)
    assert len(x) == len(y) and np.isfinite(x).all()
    out = dict(n=len(y), fail=int(y.sum()))
    if not y.any() or y.all():
        return dict(out, auc=None, balanced=None, threshold=None)
    dx = x[y, None] - x[None, ~y]
    area = float(((dx > 0).sum() + .5*(dx == 0).sum()) / dx.size)
    thresholds = np.unique(x)
    label = x[None, :] >= thresholds[:, None]
    ba = .5*(label[:, y].mean(axis=1) + (~label[:, ~y]).mean(axis=1))
    best = int(np.argmax(ba))
    return dict(out, auc=area, balanced=float(ba[best]), threshold=float(thresholds[best]))


def scores(rows, name='Xi_AS', ad=False, noise_factor=1.):
    target = 'dP_ad_eV' if ad else 'dP_eV'
    if ad:
        rows = [r for r in rows if r['ad_state'] in ('pass', 'fail')]
    y = [abs(r[target]) > noise_factor*r['sigma_eV'] for r in rows]
    x = [r[name]/(noise_factor if name.startswith('Xi_') else 1.) for r in rows]
    return roc(y, x)


def closeness(rows, ad=False):
    if ad:
        rows = [r for r in rows if r['ad_state'] in ('pass', 'fail')]
    x = np.array([r['dE_AS_eV'] for r in rows])
    y = np.array([r['dP_ad_eV' if ad else 'dP_eV'] for r in rows])
    a, b = np.polyfit(x, y, 1)
    d = np.sum((y-y.mean())**2)
    return dict(slope=float(a), intercept_eV=float(b),
                R2_fit=float(1-np.sum((y-a*x-b)**2)/d),
                R2_identity=float(1-np.sum((y-x)**2)/d),
                median_ratio=float(np.median(y/x)))


def first_pairs(rows):
    """Find the first failing field *among the samples*, without assuming monotonicity."""
    result = []
    for phi in (0, 45):
        for lam in sorted(WAVELENGTHS):
            scan = sorted((r for r in rows if r['tag']=='MgO_phi'+str(phi) and
                           r['lam_nm']==lam and r['state'] in ('pass', 'fail')),
                          key=lambda r: r['F0'])
            fail = next((i for i,r in enumerate(scan) if r['state']=='fail'), None)
            assert fail is not None
            hit = scan[fail]
            pre = scan[fail-1] if fail else None
            assert pre is None or pre['state'] == 'pass'
            def compact(r):
                return {k:r[k] for k in ('F0', 'F_VA', 'dP_eV', 'sigma_eV', 'z', 'Xi_AS', 'n_full', 'n_undr', 'slip', 'old_edge')}
            result.append(dict(phi_deg=phi, lam_nm=lam, photon_eV=hit['photon_eV'],
                               lower_pass=compact(pre) if pre else None, first_fail=compact(hit),
                               later_passes=[r['F0'] for r in scan[fail+1:] if r['state']=='pass']))
    return result


def summary(rows):
    labels = dict(Counter(r['state'] for r in rows))
    pairs = [r for r in rows if min(r['n_full'],r['n_undr'])>=2]
    good = [r for r in rows if r['state'] in ('pass','fail')]
    off = [r for r in good if r['selected']]
    metrics = dict(n=len(rows), states=labels, n_paired=len(pairs), n_classified=len(good),
                   n_zero_control=sum(r['loss_undr']==0 for r in pairs),
                   n_nonzero_control_estimates=sum(r['dP_undr_eV']!=0 for r in pairs),
                   max_z_control=max(abs(r['dP_undr_eV'])/r['sigma_undr_eV'] for r in pairs),
                   max_abs_control_eV=max(abs(r['dP_undr_eV']) for r in pairs),
                   median_abs_control_eV=float(np.median([abs(r['dP_undr_eV']) for r in pairs])),
                   n_old_edge=sum(bool(r['old_edge']) for r in good),
                   n_slip=sum(bool(r['slip']) for r in good),
                   n_selected_ad_slip=(sum(bool(r['ad_slip']) for r in off)
                                       if rows[0]['level']!='posted_method' else None),
                   first=first_pairs(rows), all_full=scores(good))
    metrics['full'] = {}
    metrics['adiabatic'] = {}
    for x in ['Xi_AS', 'Xi_Gamma', 'Xi_Kane', 'chi_AS', 'inv_sigma', 'inv_gamma', 'Bloch', 'Up_Eg', 'F0']:
        metrics['full'][x] = scores(off, x)
        metrics['adiabatic'][x] = scores(off, x, ad=True)
    metrics['signed_full'] = closeness(off)
    metrics['signed_adiabatic'] = closeness(off, ad=True)
    metrics['groups'] = {t:scores([r for r in off if r['tag']==t]) for t in TAGS}
    metrics['groups']['MgO_only'] = scores([r for r in off if r['tag'] in TAGS[:2]])
    metrics['phase_noise_rad'] = {f'{s:.2f}':scores(off, noise_factor=s/SIGMA_PHI)
                                  for s in [.05, .1, .2]}
    folds = []
    for lam in sorted({r['lam_nm'] for r in off}):
        tr = [r for r in off if r['lam_nm']!=lam]
        te = [r for r in off if r['lam_nm']==lam]
        cut = scores(tr)['threshold']
        ok = [(r['Xi_AS'] >= cut)==(r['state']=='fail') for r in te]
        folds.append(dict(held_nm=lam, n=len(te), threshold=cut,
                          correct=int(sum(ok)), accuracy=float(np.mean(ok))))
    metrics['held_out'] = folds
    metrics['mean_accuracy'] = float(np.mean([f['accuracy'] for f in folds]))
    return metrics


def count_mismatch(rows):
    sets = {
        'original_pairs':[r for r in rows if r['paired'] and not r['added']],
        'extended_pairs':[r for r in rows if r['paired']],
        'nominal_800_to_2000':[r for r in rows if r['paired'] and r['tag'] in TAGS[:2]
                               and r['lam_nm']>=800]
    }
    return {name:{str(t):dict(Counter(r['state'] for r in sub if r['template_fs']==t))
                  for t in LEVELS['review']['t2']} for name, sub in sets.items()}


def compare(a, b):
    keep = ('pass', 'fail')
    b = {key(r):r for r in b}
    common = [(r,b[key(r)]) for r in a if r['state'] in keep and b[key(r)]['state'] in keep]
    return dict(n=len(common),
                changed=sum(x['state']!=y['state'] for x,y in common),
                n_nominal=sum(x['tag'] in TAGS[:2] and x['lam_nm']>=800 for x,y in common),
                changed_nominal=sum(x['state']!=y['state'] and x['tag'] in TAGS[:2] and
                                    x['lam_nm']>=800 for x,y in common))


def main():
    arch = archive()
    original = archived_rows(arch)
    posted = [r for r in original if not r['added']]
    assert len(posted)==190 and len(original)==215
    for r in arch.values():
        if r['fit_full']['resolved'] and r['fit_undr']['resolved']:
            assert r['fit_undr']['chi2_min'] == r['fit_undr']['rmse'] == 0.
    review, mm = evaluate('review', arch)
    other, _ = evaluate('fine', arch)
    fine = [r for r in other if r['level']=='fine']
    half = [r for r in other if r['level']=='fine_20meV']
    levels = dict(posted=posted, posted_method_extended=original,
                  review=review, fine_20meV=half, fine=fine)
    metrics = {k:summary(rows) for k,rows in levels.items()}
    metrics['t2_counts'] = count_mismatch(mm)
    metrics['comparison'] = dict(interpolation=compare(original,review),
                                 propagation=compare(review,fine), gap_step=compare(half,fine))
    write_csv('fields', sorted(original+review+other, key=lambda r: (r['level'], key(r))))
    write_csv('t2_mismatch', sorted(mm, key=lambda r:(key(r),r['template_fs'])))
    dump('collapse_metrics', metrics)
    for name in levels:
        m = metrics[name]
        print(name, 'paired', m['n_paired'], 'classified', m['n_classified'],
              'max |undressed|', m['max_abs_control_eV'])
        print('  Full', m['full']['Xi_AS'], 'Adiabatic', m['adiabatic']['Xi_AS'])
        print('  First fail (milli-a.u.)', [round(p['first_fail']['F0']*1000) for p in m['first']])
    print('T2 tests', metrics['t2_counts'])
    print('Comparisons', metrics['comparison'])


if __name__ == '__main__':
    main()
