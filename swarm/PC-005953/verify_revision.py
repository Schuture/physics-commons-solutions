"""Audit the archived fits, revised fits, field samples and classification counts.

This uses the phase libraries directly, without invoking the production fitter
or the C solver. Run with python3 (assertions enabled) after analysis_revision.py.
"""
import csv
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / 'data'
ORDERS = (800, 1030, 1300, 1600, 2000)
KEEP = ('pass', 'fail')


def read(name):
    return json.loads((DATA / (name + '.json')).read_text())


def table(name):
    def parse(v):
        if v in ('True', 'False', ''):
            return {'True': True, 'False': False, '': None}[v]
        try:
            return float(v)
        except ValueError:
            return v
    with (DATA / (name + '.csv')).open() as f:
        return [{k:parse(v) for k,v in r.items()} for r in csv.DictReader(f)]


def key(r):
    return tuple(r[k] for k in ('phi_deg', 'lam_nm', 'F0', 'eg0_ev', 'vsp_ev'))


def near(x, y, atol=1.e-8):
    assert math.isclose(x, y, abs_tol=atol, rel_tol=1.e-9), (x,y)


def archived_control(rows):
    old = {}
    for suite in ('suite1a_phi0', 'suite1b_phi45', 'suite2_ablation', 'suite1b_phi45_low'):
        for r in read(suite+'_fine'):
            assert key(r) not in old
            old[key(r)] = r
    assert len(old) == len(rows) == 215
    residual = []
    for r in rows:
        original = old[key(r)]
        f, u = original['fit_full'], original['fit_undr']
        if not f['resolved'] or not u['resolved']:
            assert r['state'] == 'unresolved'
            continue
        assert u['chi2_min'] == u['rmse'] == 0.
        near(r['dP_eV'], f['P']-r['eg0_ev'])
        near(r['sigma_eV'], f['sigma_F0'])
        if not r['added']:
            residual.append(abs(u['P']-r['eg0_ev']))
    assert len(residual) == 186 and np.median(residual) == 0.
    near(max(residual), .005545455)
    print('Original controls with zero grid residual', len(residual),
          'maximum interpolated displacement (eV)', max(residual))


def refit(obs, pred, n, step):
    """Use complex chord lengths for the circular loss and wrapped slopes."""
    A, B, phi = obs[:,1:].T
    mask = (B >= .001*max(B)) & (B >= .05*(A+1.e-30)) & (max(B)>0)
    assert np.count_nonzero(mask) == n
    if n < 2:
        return None
    pred = pred[:,mask]
    inv_var = 100./(1+(.03*max(B)/B[mask])**2)
    chord = np.abs(np.exp(1j*pred)-np.exp(1j*phi[mask]))
    loss = (inv_var * chord**2).sum(axis=1)
    j0 = round(.4/step)
    k = int(np.argmin(loss))
    err = (k-j0)*step
    edge = k == 0 or k == len(loss)-1
    if not edge and loss[k] != 0:
        l, m, r = loss[k-1:k+2]
        if l+r-2*m > 1.e-12:
            err += step*(l-r)/(2*(l+r-2*m))
    d = pred[j0+1]-pred[j0-1]
    slope = ((d+np.pi)%(2*np.pi)-np.pi)/(2*step)
    sigma = 1/math.sqrt(sum(inv_var*slope**2))
    return err, sigma, 'edge' if edge else ('fail' if abs(err)>sigma else 'pass'), loss[k]


def audit_phases(rows, mm, level):
    tests = 0
    settings = {r['level']:{} for r in rows}
    for r in rows:
        settings[r['level']][key(r)] = r
    mismatch = {(key(r), r['template_fs']):r for r in mm}
    with np.load(DATA/f'phases_{level}.npz',allow_pickle=False) as lib:
        m = json.loads(str(lib['metadata']))
        assert len(m['points']) == 215
        times = m['config']['t2']
        assert times == ([2.,1.8,2.2] if level=='review' else [2.])
        for i, point in enumerate(m['points']):
            obs = lib[f'obs_{i:03}']
            libph = lib[f'phase_{i:03}']
            assert libph.shape == (len(times),121,len(obs[0]))
            assert np.array_equal(obs[3,:,3],libph[0,40])
            for stride in ([1,2] if level == 'fine' else [1]):
                name = level if stride == 1 else 'fine_20meV'
                r = settings[name][key(point)]
                near(r['pop_end'], float(lib[f'pop_{i:03}']))
                for j, field, suffix in [(0,'n_full',''),(1,'n_ad','_ad'),(3,'n_undr','_undr')]:
                    z = refit(obs[j], libph[0,::stride], r[field], .01*stride)
                    if z is None:
                        assert r['dP'+suffix+'_eV'] is None
                        continue
                    dp, sig, label, loss = z
                    near(r['dP'+suffix+'_eV'], dp)
                    near(r['sigma'+suffix+'_eV'], sig)
                    if j == 0 and r['n_undr'] >= 2:
                        assert r['state'] == label
                        near(r['loss_grid'], loss)
                    elif j == 1:
                        assert r['ad_state'] == label
                    elif j == 3:
                        assert dp == loss == 0.
                    tests += 1
            if level == 'review':
                for j, t in enumerate(times):
                    u = mismatch[key(point),t]
                    assert u['data_fs']==2. and u['paired']==(min(r['n_full'],r['n_undr'])>=2)
                    z = refit(obs[3],libph[j],u['n_undr'],.01)
                    if z is None:
                        assert u['state']=='unresolved'
                        continue
                    dp, sig, label, loss = z
                    assert u['state']==label
                    near(u['dP_eV'],dp)
                    near(u['sigma_eV'],sig)
                    near(u['loss_grid'],loss)
                    tests += 1
    print(level, 'independently checked fits', tests)


def mismatch_counts(rows, metrics):
    assert len(rows) == 3*215
    for group, keep, total, expected in [
            ('original_pairs',lambda r: not r['added'],186,[49,0,41]),
            ('extended_pairs',lambda r: True,204,[59,0,46]),
            ('nominal_800_to_2000',lambda r: r['tag'].startswith('MgO') and
             r['lam_nm'] in ORDERS,107,[39,0,29])]:
        for t, fail in zip([1.8,2.,2.2],expected):
            subset = [r for r in rows if r['template_fs']==t and r['paired'] and keep(r)]
            counts = Counter(r['state'] for r in subset)
            assert len(subset)==total and counts['fail']==fail
            assert counts==metrics[group][str(t)]
            example = [r for r in subset if key(r)==(0,1030,.009,7.8,1.9)]
            assert len(example)==1
            rec = example[0]
            dp, s = {1.8:(.071068749,.025180760),2.:(0.,.020903194),
                     2.2:(-.040014975,.020158078)}[t]
            near(rec['dP_eV'],dp)
            near(rec['sigma_eV'],s)
    extra = read('t2_mesh_check')
    assert key(extra['point']) == (0,1030,.009,7.8,1.9)
    assert extra['Nk']==extra['spc']==256 and extra['data_fs']==2.
    obs = np.array(extra['obs'])
    for fit, phases in zip(extra['fits'],extra['phases']):
        dp, sig, label, loss = refit(obs,np.array(phases),5,.01)
        near(dp,fit['dP'])
        near(sig,fit['sigma'])
        near(loss,fit['loss'])
        assert label==fit['state']==('pass' if fit['template_fs']==2. else 'fail')
    print('Template T2 = 1.8, 2.0, 2.2 fs. Original undressed failures 49, 0, 41 of 186.')


def check_score(points, score, column, target):
    """Check pairwise ROC by midranks, and the chosen cutoff by direct counts."""
    data = sorted((r[column],abs(r[target])>r['sigma_eV']) for r in points)
    pos = sum(y for _,y in data)
    neg = len(data)-pos
    assert len(data)==score['n'] and pos==score['fail']
    assert min(pos,neg)>0
    rank_sum = 0.
    i = 0
    best = 0.
    while i < len(data):
        j = i+1
        while j < len(data) and data[j][0]==data[i][0]:
            j += 1
        rank_sum += .5*(i+1+j)*sum(y for _,y in data[i:j])
        sens = sum(y for _,y in data[i:])/pos
        spec = sum(not y for _,y in data[:i])/neg
        best = max(best,.5*(sens+spec))
        i = j
    near((rank_sum-.5*pos*(pos+1))/(pos*neg),score['auc'])
    t = score['threshold']
    at_t = .5*(sum(y and x>=t for x,y in data)/pos+sum(not y and x<t for x,y in data)/neg)
    near(best,score['balanced'])
    near(best,at_t)


def check_level(name, rows, report):
    assert len(rows)==len(set(map(key,rows)))==report['n']
    assert Counter(r['state'] for r in rows)==report['states']
    for r in rows:
        near(r['F_VA'],51.422067*r['F0'])
        paired = min(r['n_full'],r['n_undr'])>=2
        assert paired == (r['state']!='unresolved')
        if r['state'] in KEEP:
            near(r['z'],abs(r['dP_eV'])/r['sigma_eV'])
            near(r['Xi_AS'],r['dE_AS_eV']/r['sigma_eV'])
            assert (r['state']=='fail')==(r['z']>1.)
        assert r['selected']==(r['state'] in KEEP and r['eg0_ev']>=5.5*r['photon_eV']
                              and r['pop_end']<.25 and not r['slip'])
    chosen = [r for r in rows if r['selected']]
    for kind, target in [('full','dP_eV'),('adiabatic','dP_ad_eV')]:
        use = [r for r in chosen if kind=='full' or r['ad_state'] in KEEP]
        for variable, metric in report[kind].items():
            check_score(use,metric,variable,target)
    hits = []
    for pair in report['first']:
        scan = [r for r in rows if r['lam_nm']==pair['lam_nm'] and
                r['phi_deg']==pair['phi_deg'] and r['tag'].startswith('MgO')]
        f = min(r['F0'] for r in scan if r['state']=='fail')
        passed = [r['F0'] for r in scan if r['state']=='pass']
        prev = max((x for x in passed if x<f),default=None)
        assert f == pair['first_fail']['F0']
        assert prev == (pair['lower_pass'] or {}).get('F0')
        assert sorted(x for x in passed if x>f)==pair['later_passes']
        if name in ('review','posted_method_extended'):
            assert prev is not None
        hits.append((pair['phi_deg'],pair['lam_nm'],int(round(f*1000))))
    assert [(a,b) for a,b,_ in hits] == [(a,b) for a in [0,45] for b in ORDERS]
    print(name, 'first failures (0 and 45 deg, milli au)', [c for _,_,c in hits],
          'selected',len(chosen), 'AUC', round(report['full']['Xi_AS']['auc'],6))


def analytic_stark(r, samples):
    """Independent symmetry-line evaluation in eV, using |d| = |d alpha/dk|.

    D = s-p is a polynomial in u = 1-cos(h*k). Its coefficients below
    follow from the four hopping integrals in solution.md, section 2.1.
    """
    phi, wavelength, field, eg, vsp = key(r)
    ev = 27.211386245988
    om = 45.56335/wavelength
    t = (np.arange(samples)+.5)*2*np.pi/samples
    length = math.sqrt(2) if phi==45 else 1.
    h = .5*(4.212/.529177210903)/length
    arg = -h*(field/om)*np.sin(t)
    c, s = np.cos(arg), np.sin(arg)
    u = 1-c
    a, b = (9.96, -2.64) if phi==45 else (4.88, 0.)
    diag = eg+a*u+b*u**2
    diag_deriv = (a+2*b*u)*h*s
    off = 2*length*vsp*s
    off_deriv = 2*length*vsp*h*c
    gap = np.hypot(diag,2*off)
    dipole = (diag*off_deriv-off*diag_deriv)/gap**2
    return np.mean(2*(ev*field*np.cos(t)*dipole)**2*gap/(gap**2-(ev*om)**2))



def stark_check(rows):
    library = np.array([r['dE_AS_eV'] for r in rows])
    analytic = np.array([analytic_stark(r,64) for r in rows])
    finer = np.array([analytic_stark(r,1024) for r in rows])
    assert np.allclose(analytic,library,rtol=1.e-7,atol=1.e-10)
    print('Max relative difference vs analytic dipole at 64 nodes',
          np.max(np.abs(analytic/library-1)))
    print('Max relative change of analytic estimate 64 to 1024 nodes',
          np.max(np.abs(finer/analytic-1)))
    for level in ('review','fine'):
        mask = [r['selected'] and r['level']==level for r in rows]
        selected = [r for r,b in zip(rows,mask) if b]
        sig = np.array([r['sigma_eV'] for r in selected])
        y = np.array([r['state']=='fail' for r in selected])
        x = finer[mask]/sig
        area = np.mean([float(a>b)+.5*float(a==b) for a in x[y] for b in x[~y]])
        print(level,'max relative shift change on selected rows',
              np.max(np.abs(finer[mask]/analytic[mask]-1)), 'full AUC at 1024 nodes', area)


def check_examples(rows):
    lookup = {(r['level'],key(r)):r for r in rows}
    for field in [.009,.012,.015,.018,.021]:
        r = lookup['posted_method',(0,1030,field,7.8,1.9)]
        assert (r['state']=='pass') == (field>=.015)
    for lam,field,dp,s in [(1600,.007,.029291,.015605),(1300,.008,.029306,.012708)]:
        r = lookup['review',(45,lam,field,7.8,1.9)]
        near(r['dP_eV'],dp,1.e-6)
        near(r['sigma_eV'],s,1.e-6)
        assert r['state']=='fail'
    added = [r for r in rows if r['level']=='review' and r['added']]
    assert Counter(r['state'] for r in added)=={'pass':13,'fail':5,'unresolved':7}
    weak = {(e['Nk'],e['point']['F0']):e for e in read('weak_800')}
    for nk,f,n,state in [(64,.0085,3,'pass'),(256,.0085,3,'pass'),
                         (256,.00786,2,'pass'),(256,.00787,3,'fail')]:
        r = weak[nk,f]
        assert r['fit_full']['n']==n and r['fit_full']['state']==state
        assert r['fit_undr']['state']=='pass'
        if f<.008:
            d = r['cuts_full']
            retained = [a>=.001 and b>=.05 for a,b in zip(d['B_over_peak'],d['B_over_A'])]
            assert retained==d['retained'] and sum(retained)==n
    conv = table('convergence')
    assert len(conv)==11*13
    for r in conv:
        near(r['z'],abs(r['dP_eV'])/r['sigma_eV'])
        if (r['lam_nm'],r['F0']) in [(1600,.007),(1300,.008)]:
            assert r['state']=='fail'
        if r['step_eV']==.010 and (r['Nk'],r['spc']) in [(64,128),(256,256)]:
            name = 'review' if r['Nk']==64 else 'fine'
            a = lookup[name,(r['phi_deg'],r['lam_nm'],r['F0'],7.8,1.9)]
            near(a['dP_eV'],r['dP_eV'])
            near(a['sigma_eV'],r['sigma_eV'])
    comparisons = read('solver_comparison')
    assert len(comparisons)==5
    assert max(q['max_phase_difference_rad'] for q in comparisons)<1.e-6


def main():
    if not __debug__:
        raise RuntimeError('Run without -O to enable checks.')
    rows = table('fields')
    mm = table('t2_mismatch')
    results = read('collapse_metrics')
    assert len(rows)==860
    posted = [r for r in rows if r['level']=='posted_method']
    archived_control(posted)
    for level in ('review','fine'):
        audit_phases(rows,mm,level)
    mismatch_counts(mm, results['t2_counts'])
    check_level('posted',[r for r in posted if not r['added']],results['posted'])
    check_level('posted_method_extended',posted,results['posted_method_extended'])
    for name in ('review','fine','fine_20meV'):
        check_level(name,[r for r in rows if r['level']==name],results[name])
    check_examples(rows)
    stark_check(rows)
    print('All data checks passed.')


if __name__ == '__main__':
    main()
