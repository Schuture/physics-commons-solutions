"""Numerical consistency checks for the revised PC-012045 data.

No bath iteration is needed. RISB occupations use full square meshes and
analytic two-by-two eigenvalues. The ED density is checked with a direct
four-by-four matrix inverse on the full square mesh. Run from any directory.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from verify_embedding import verify as verify_embedding, verify_seeds
from scipy.special import expit

from models import (build_hk_ba_2d, build_hk_ba_3d, make_kgrid_3d_irred,
                    model_luo2023, local_h0_ba, lowdin_11orb_check)

HERE = Path(__file__).resolve().parent


def read(filename):
    return json.loads((HERE / filename).read_text())


def require(x, label):
    if not x:
        raise ValueError(label)


def close(a, b, tol=1.e-9):
    np.testing.assert_allclose(a, b, atol=tol, rtol=0.)


def verify_risb():
    d = read("risb_comparison.json")
    rows = d["rows"] + d["single_sweep"]
    require(len(d['single_sweep']) == 10, "single-site sweep length")
    require(all(r['eM_phys'] > 0 for r in d["single_sweep"]), "single-site diagnostic")
    errs, filling, gammas, sorting = [], [], [], []
    for r in rows:
        require(r['converged'] and r['err'] < 1.e-8, "RISB equation residual")
        p = d['parameters'][r['model']]
        nk = r['nk']
        c = np.cos(np.arange(nk)*2.*np.pi/nk)
        u, v = c[None, :], c[:, None]
        z = np.array(r['Z'])
        close(z, np.square(r['R']))
        require(min(z) > 0., "Z")
        lam = np.array(r['Lam']) - r['mu']
        for m in ('x', 'z'):
            require(2*p['t1'+m] + 4*abs(p['t2'+m]) < 0., 'monotone diagonals')
        n_tot = 0.
        for offset, sign in ((0, 1), (2,-1)):
            def diagonal(m, i):
                eps = 2*p['t1'+m]*(u+v) + 4*p['t2'+m]*u*v
                if r['solver'] == 'RISB-single':
                    eps += sign*p['tp'+m]
                return lam[i] + z[i]*eps
            xx, zz = diagonal('x', offset), diagonal('z', offset+1)
            xz = (2*np.sqrt(z[offset]*z[offset+1]) *
                  (p['t3xz']+sign*p['t4xz'])*(u-v))
            gap = np.hypot(xx-zz, 2*xz)
            lower = (xx+zz-gap)/2.
            upper = (xx+zz+gap)/2.
            f0, f1 = expit(-r['beta']*lower), expit(-r['beta']*upper)
            n_tot += 2.*(f0+f1).mean()
            if offset == 0:
                first = lower
                im = nk//2
                require(xx[im, im] > zz[im, im], 'even-band ordering at M')
                require(r['eM_phys'] + 4*p['t1z'] - 8*p['t2z'] < 0., 'edge test')
                close(lower.max(), zz[im,im])
                close(lower.max(), r['eM_qp'])
                close(lower.max()/z[1], r['eM_phys'])
                close(2*f0.mean(), r['n_gamma_qp'])
                gammas.append(abs(2*f0.mean()-r['n_gamma_qp']))
        if r['solver']=='RISB-dimer':
            n_sorted = 2*expit(-r['beta']*np.minimum(first,lower)).mean()
            close(n_sorted,r['n_lowest_sorted'])
            close(n_sorted,r['n_gamma_qp'],1.e-10)
            sorting.append(abs(n_sorted-r['n_gamma_qp']))
        close(n_tot, 3., 1.e-8)
        filling.append(abs(n_tot-3.))
        errs.append(r['err'])
    def one(name, U, J, dc="none", nk=96, beta=145.):
        matches = [r for r in d['rows'] if (r['model'], r['U'], r['J'], r['dc_mode'],
                                            r['nk'], r['beta']) == (name,U,J,dc,nk,beta)]
        require(len(matches) == 1, 'unique comparison point')
        return matches[0]
    dc = [one('L',4.,.8,x)['eM_phys'] for x in ['none','hf_sc','hf_bare']]
    close(dc, dc[0])
    cuts = []
    for u,j in [(3.,0.), (3.,.75), (4.,1.), (5.,1.)]:
        base, sub = one('L',u,j), one('L',u,j,'hf_sc')
        shift = (u-5*j)*(sub['n_z']-sub['n_x'])/2.
        if u == 5*j:
            close(base['eM_phys'],sub['eM_phys'])
        cuts.append(dict(U=u,J=j,none=base['eM_phys'],hf_sc=sub['eM_phys'],
                         relative_HF=shift,n_gamma_hf_sc=sub['n_gamma_qp']))
    mesh = {}
    for name, sub in [('L','none'), ('L','hf_sc'), ('S','hf_sc')]:
        vals = [one(name,3.7,.6,sub,n)['eM_phys'] for n in [40,48,64,96,128]]
        require(all(x*vals[0] > 0 for x in vals), 'mesh sign change')
        mesh[name+'_'+sub] = abs(vals[-1]-vals[-2])
    abl = {r['name']: r for r in read('ablation_96.json')}
    base = abl['Luo2023 (full)']['hfsc_eM']
    close(base, one('L',3.7,.6,'hf_sc')['eM_phys'])
    changes = {k: abl['Luo + '+k+'=0']['hfsc_eM'] - base for k in ['t2x','t4xz']}
    h = d['hartree_fock']
    close(h['sig_x']-h['sig_z'], (h['U']-5*h['J'])*(h['n_z']-h['n_x'])/2.)
    return dict(points=len(rows), max_residual=max(errs),
                max_dimer_sort_difference=max(sorting),
                max_filling_error=max(filling), max_band_occupation_error=max(gammas),
                dc_spread_at_4_08=np.ptp(dc), hund_cuts=cuts, delta_D_96_to_128=mesh,
                change_D_hf_sc=changes)


def hf_sensitivity(s):
    """Difference in the orbital HF splitting for two density inputs."""
    n = np.array(s['n_imp_orb'])
    nx, nz = (n[:2]+n[2:])/2.
    return (s.get('U',3.7)-5*s.get('J',.6))/2 * ((nz-nx)-(s['n_z']-s['n_x']))


def verify_bath(s):
    """Use full saved self-energy, not the archived Boolean gamma field."""
    st = s['settings']
    require(st['dc_mode']=='hf_sc' and st['U']==3.7 and st['J']==.6 and st['nk']==32
            and st['beta']==145. and st['n_tot']==3., 'bath conditions')
    require(len(s['trace'])==s['iters'], 'trace length')
    close(s['err'], s['trace'][-1]['err'])
    require(s['converged'] == (s['err'] < st['tol'] and s['iters']>=4), 'iteration test')
    close(sum(s['n_imp_orb']), s['n_imp'])
    close(s['trace'][-1]['n_imp'], s['n_imp'])
    close(s['trace'][-1]['fit_errs'], s['fit_errs'])
    p = model_luo2023()
    beta, mu = s['beta'], s['mu']
    n = st['nk']
    k = 2*np.pi*np.arange(n)/n
    kx, ky = np.meshgrid(k, k)
    h = build_hk_ba_2d(p, kx.ravel(), ky.ravel())
    hm = build_hk_ba_2d(p, np.array([np.pi]), np.array([np.pi]))[0,1,1]
    iw = 1j*np.pi*(2*np.arange(st['n_iw'])+1)/beta
    sg = np.array(s['sigma_re']) + 1j*np.array(s['sigma_im'])
    require(sg.shape == (4,st['n_iw']), 'self-energy shape')
    g = np.empty_like(sg)
    for a, w in enumerate(iw):
        inv = np.linalg.inv(np.diag(w+mu-sg[:,a])-h)
        g[:,a] = np.diagonal(inv, axis1=1, axis2=2).mean(axis=0)
    eps = np.diag(h.mean(axis=0))
    tail = eps+sg[:,-1].real-mu
    nlat = 2*expit(-beta*tail) + 4/beta*(g-1/(iw-tail[:,None])).real.sum(axis=1)
    close(nlat, s['n_orb_ba'])
    close(nlat.sum(), s['n_lat'])
    close(nlat.sum(), 3., 2.e-6)
    d = hm + sg[1].real - mu
    estimates = {'iw0': float(d[0])}
    for nf in (2,3,4,5):
        mat = np.column_stack((np.ones(nf), iw[:nf].imag**2))
        estimates[str(nf)] = float(np.linalg.lstsq(mat, d[:nf], rcond=None)[0][0])
    close(estimates['3'], s['eM_zp_0'])
    close(estimates['iw0'], s['eM_zp_iw0'])
    close((1./(iw[0]+mu-hm-sg[1,0])).real, s['re_GM_iw0'])
    # Loss evaluated again against the final mixed lattice target. Solver
    # fit_errs refer to the input of the last iteration and differ slightly.
    delta = iw+mu-eps[:,None]-sg-1/g
    fit = []
    nf = st['n_fit']
    for a, bp in enumerate(s['bath']):
        e, v = np.split(np.asarray(bp),2)
        require(len(e)==st['bath_counts'][a], 'wrong bath allocation')
        pred = (v[:,None]**2/(iw-e[:,None])).sum(axis=0)
        fit.append(np.average(abs(pred[:nf]-delta[a,:nf])**2,
                              weights=iw[:nf].imag**(-st['weight_pow'])))
    return dict(D=estimates['3'], estimates=estimates,
                spread=max(estimates.values())-min(estimates.values()),
                residual=s['err'], passed_iteration_test=s['converged'],
                n_lat=sum(nlat), n_imp=s['n_imp'], deficit=3.-s['n_imp'],
                delta_hf_xz_from_densities=hf_sensitivity(s),
                fit_errs=s['fit_errs'], fit_on_final_lattice=fit)


def legacy_series():
    """Use the short self-energy archive separately from the rounded table."""
    s = next(r for r in read('ed_sigma_curves.json')
             if r['label'] == 'ED6(1212) Luo U3.7 J0.6 hf_sc')
    w = np.array(s['wn_30'])
    close(w, (1+2*np.arange(30))*np.pi/s['beta'])
    p = model_luo2023()
    m = np.array([np.pi])
    hm = build_hk_ba_2d(p, m, m)[0,1,1]
    y = hm + np.array(s['re_sig_30'][1])-s['mu']
    est = {'iw0':float(y[0])}
    for nf in (2,3,4,5):
        X = np.column_stack((np.ones(nf), w[:nf]**2))
        est[str(nf)] = float(np.linalg.lstsq(X, y[:nf], rcond=None)[0][0])
    close(est['3'], s['eM_zp_0'])
    close(est['iw0'], s['eM_zp_iw0'])
    return dict(D=est['3'], estimates=est, residual=s['err'],
                n_imp=sum(s['n_imp_orb']), iters=s['iters'],
                passed_iteration_test=s['converged'], source='ed_sigma_curves.json')


def thermal_update(code, reference):
    data = read(f'thermal_validation_{code}.json')
    close(data['D_input'], reference['D'])
    rows = data['steps']
    require([(r['split'],r['k_states'],r['odd_states'],r['weight_cut']) for r in rows]==
            [(False,8,4,1.e-4),(True,8,4,1.e-4),(True,16,4,1.e-4),
             (True,16,8,1.e-4),(True,16,8,1.e-6)], 'thermal tests')
    for row in rows:
        close(row['change_vs_baseline'], row['D_after_step'] - rows[0]['D_after_step'])
        require(row['D_after_step']*reference['D']>0., 'one-step sign')
    require(abs(rows[1]['change_vs_baseline'])<1.e-7, 'resolvent split')
    require(abs(rows[2]['D_after_step']-rows[1]['D_after_step'])<1.e-7, 'state cutoff')
    return dict(after_step=rows[0]['D_after_step'], after_step_16=rows[2]['D_after_step'],
                parity_change=rows[1]['change_vs_baseline'],
                odd_cutoff_change=rows[3]['D_after_step']-rows[2]['D_after_step'],
                weight_cutoff_change=rows[4]['D_after_step']-rows[3]['D_after_step'],
                tighter_update=rows[4]['D_after_step'], tighter_residual=rows[4]['residual'],
                state_cutoff_change=rows[2]['D_after_step']-rows[1]['D_after_step'])


def verify_sector(s):
    """Audit the scan, including the rejected six-bath control."""
    st = s['settings']
    require(not st['use_boltzmann'], 'fixed-sector test')
    out = verify_bath(s)
    up, down, par, xpar = s['key']
    n0 = up+down
    expected = {((n+1)//2, n//2, a, b) for n in range(n0-2, n0+3)
                for a in (0,1) for b in (0,1)}
    expected.add((up+1,down-1,par,xpar))
    scan = s['scan']
    require(len(scan)==21 and {tuple(c['key']) for c in scan} == expected,
            'incomplete fixed-sector scan')
    require(max(s['eigen_residuals']) < 1.e-7, 'eigenpair residual')
    for c in scan:
        close(c['energy'] - s['eigenvalue'], c['dE'])
        require(c['residual'] < 1.e-7, 'scan residual')
        if c['key']==s['key']:
            close(c['dE'], 0., 1.e-7)
    lowest = min((c for c in scan if c['key']!=s['key']),key=lambda c:c['dE'])
    require(s['checked']==(lowest['dE']>=-1.e-7), 'sector flag')
    # Verify bath star and the last, pre-mixing impurity on-site energies.
    h = np.asarray(s['h_final'])
    trace = s['trace'][-1]
    dc = local_h0_ba(model_luo2023())-np.diag(h)[:4]-trace['mu']
    close(dc[:2], dc[2:])
    close(dc[:2].sum(), (1.5*s['U']-2.5*s['J'])*trace['n_lat']/2.)
    hstar = np.zeros_like(h)
    hstar[:4,:4] = np.diag(np.diag(h)[:4])
    j = 4
    for a, bp in enumerate(s['bath']):
        e, v = np.split(np.asarray(bp),2)
        for eps, amp in zip(e,v):
            hstar[j,j] = eps
            hstar[j,a] = hstar[a,j] = amp
            j += 1
    close(hstar,h)
    out.update(tracked=s['key'], lowest_other_key=lowest['key'],
               dE_other=lowest['dE'], passed_sector_scan=s['checked'],
               sectors=len(scan), max_scan_residual=max(c['residual'] for c in scan))
    return out


def ancillary():
    d = read("risb_results.json")
    traj = d['pressure_trajectory']
    require(len(traj)==12, 'illustrative trajectory')
    path_res = max(max(x['single_err'], x['dimer_err']) for x in traj)
    require(path_res < 1.e-8, 'trajectory residuals')
    for x in traj:
        close(x['attempts'][-1]['err'], x['dimer_err'])
        close(x['tpz'], -.635*x['hop_scale'])
    require(all(x['converged'] for x in d['doping_sweep']), 'filling sweep')
    rows = [r for table in d['phase_diagram'].values() for r in table]
    require(len(rows)==540 and all(x['converged'] for x in rows), 'RISB grid')
    require(all(x['gamma_present']==(x['eM_phys']>0.) for x in rows), 'RISB signs')
    roots = next(row for row in d["hysteresis_ju020"] if row['U']==3.86)
    require(roots['fwd_eM'] > 0. > roots['bwd_eM'], 'opposite signs')
    require(max(roots['fwd_err'],roots['bwd_err']) < 1.e-8, 'two roots')
    p = model_luo2023(t_ib1_z=.04, t_ibc_z=.02)
    kx, ky, kz, w = make_kgrid_3d_irred(28, 12)
    h = build_hk_ba_3d(p, kx, ky, kz)
    close(np.diag(np.einsum('k,kij->ij', w, h)).real, local_h0_ba(p))
    m = np.full_like(kz,np.pi)
    hm = build_hk_ba_3d(p,m,m,kz)
    close(hm[:,1,3],0.)
    close(np.ptp(hm[:,1,1].real), .08)
    for r in d['interbilayer_3d']:
        require(r['converged'], '3D root')
        close(r['eM_max']-r['eM_min'], 4*abs(r['tibc']))
    for r in read("lowdin_dp_results.json")["no_pp"]["rows"]:
        q, _ = lowdin_11orb_check(r['d_eps_d'])
        for k, j in [('dE_eff','dE_eff'),('t1x','t1x_eff'),('t1z','t1z_eff'),
                     ('tpz','tpz_eff'),('t3xz','t3xz_eff'),('eM_zp_minus_ex','eM_zp_rel_ex')]:
            close(r[k],q[j])
    return dict(phase_points=len(rows), two_seeds=roots, max_path_residual=path_res, max_grid_residual=max(x['err'] for x in rows),
                max_offdiag_at_M=float(abs(hm[:,1,3]).max()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true",help="also save review_checks.json")
    args = parser.parse_args()
    bath = {bc:verify_bath(read('bath_'+bc+'.json')) for bc in ['1111','1212','2121']}
    require(bath['1212']['D']>0.>bath['2121']['D'], 'six-bath sign comparison')
    for code,row in bath.items():
        record = read('bath_'+code+'.json')
        st = record['settings']
        require(tuple(map(int,code))==tuple(st['bath_counts']), 'layout mismatch')
        require(row['passed_iteration_test'] and st['use_boltzmann'], 'thermal stopping test')
        require((st['n_iw'],st['n_fit'],st['weight_pow'],st['mix'],st['k_states']) ==
                (200,80,1.,.45,8), 'thermal fit settings')
        require(all(value*row['D'] > 0. for value in row['estimates'].values()),
                'frequency dependence of sign')

    check = legacy_series()
    pos = read('bath_1212.json')
    # The output of step 25 is the input to step 26 after adjusting mu.
    close(pos['trace'][25]['eM_in'], check['D'], 1.e-5)
    close(pos['trace'][24]['n_imp'], check['n_imp'], 1.e-5)
    close(pos['trace'][24]['err'], check['residual'], 1.e-5)
    history = read('ed_results.json')
    four = next(r for r in history if r['label']=='ED4(1111) U3.7 hf_sc')
    old = read('ed_final_summary.json')
    six = next(r for r in old if r['label']=='ED6(1212) Luo U3.7 J0.6 hf_sc')
    close(four['eM_zp_0'], -.121, .0005)
    close(six['eM_zp_0'], .070, .0005)
    close(sum(six['n_imp_orb']),2.59,.01)
    close(six['eM_zp_0'], bath['1212']['D'], .0001)
    ground = {bc:verify_sector(read('ground_'+bc+'.json')) for bc in ['2121','2222','2222_from_1212']}
    require(not ground['2121']['passed_sector_scan'], 'six-bath negative control')
    require(ground['2222']['passed_sector_scan'] and ground['2222']['passed_iteration_test'],
            'eight-bath scan and residual')
    require(ground['2222_from_1212']['passed_sector_scan'] and
            ground['2222_from_1212']['passed_iteration_test'], 'second start')
    eight = read('ground_2222.json')
    ground['2222']['relative_weight_other'] = float(
        np.exp(-eight['beta']*ground['2222']['dE_other']))
    # Distinct sectors give orthogonal states. For nonzero Sz include
    # the spin-reflected partner, which has the same grand energy.
    z_scan = sum((1 + int(c['key'][0] != c['key'][1])) * np.exp(-eight['beta']*c['dE'])
                 for c in eight['scan'])
    ground['2222']['relative_scan_partition_sum'] = float(z_scan)
    ground['2222']['tracked_share_in_scan'] = float(1./z_scan)
    validation = read("ground_validation.json")
    require(max(validation['diffs'].values()) < 1.e-6, 'unsplit solver comparison')
    for suffix in ('','_from_1212'):
        eight = read('ground_2222'+suffix+'.json')
        v = read('eight_validation'+suffix+'.json')
        require(v['sector']==eight['key'] and v['lanczos']==[120,200], 'Lanczos settings')
        close(v['last_unmixed_residual'], eight['err'])
        close(v['mu_recheck'], eight['mu'], 1.e-6)
        close(v['D_recheck'], eight['eM_zp_0'], 1.e-6)
        require(abs(v['intercept_change']) < 1.e-7, 'Lanczos intercept')
        require(v['residual_after_mixing_200'] < eight['settings']['tol'], 'post-mixing residual')
    out = dict(archived_25=legacy_series(),
               delta_hf_xz_rounded_1212=hf_sensitivity(six),
               risb=verify_risb(), embedding=verify_embedding(read('risb_comparison.json')),
               seeds=verify_seeds(read('risb_comparison.json'),read('seed_checks.json')),
               baths=bath, fixed_sector=ground,
               thermal_update={code:thermal_update(code,bath[code]) for code in ['1212','2121']},
               delta_six_baths=bath['1212']['D']-bath['2121']['D'],
               auxiliary=ancillary())
    txt = json.dumps(out,indent=2,allow_nan=False) + '\n'
    if args.write:
        (HERE/'review_checks.json').write_text(txt)
    print(txt, end='')
    print('Recomputed crossing diagnostics and density checks passed.')


if __name__ == '__main__':
    main()
