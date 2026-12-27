"""Consistency checks for the released numbers, independent of check.py.

This is a short replay. bash repro.sh is the full numerical reproduction.
Run with Python assertions enabled.
"""
import json
import math
import numpy as np

import analyze_measurability as am
import spectroscopy as spec
import tail_fit
from tables import read, DATA, detkeys

if not __debug__:
    raise RuntimeError("Run without -O")


def close(x, y, rtol=2e-7, atol=1e-12):
    np.testing.assert_allclose(x, y, rtol=rtol, atol=atol)


def finite(value):
    if isinstance(value, float):
        assert math.isfinite(value)
    if isinstance(value, list):
        for v in value:
            finite(v)
    if isinstance(value, dict):
        for v in value.values():
            finite(v)


def source_and_waveforms(db):
    src = read("source_checks")
    flux = src['circular_flux']
    assert len(flux)==6
    for row in flux:
        ref = {2:1.7063e-4,3:2.5471e-5}[row['ell']]
        close(row['reference'],ref)
        close(row['flux']/ref-1,row['fractional_change'])
    assert .05 < flux[0]['fractional_change'] < .07
    assert flux[2]['source']=='martel' and abs(flux[2]['fractional_change'])<.002
    assert max(src['radial_D100']['max_scaled_FG_diff'])<1.e-11
    assert src['radial_D100']['max_diff_over_peak'] < 1.e-10
    e = src['ecc_e0.9']['production']
    for j in ('h_peak','A200','p_t','t_cross'):
        close(e[j],db['ecc_e0.9'][j])
    refit(db)


def refit(db):
    summary = json.loads((DATA/'waveform_summary.json').read_text())
    waves = {}
    for name,r in summary['radial_infalls'].items():
        waves['rad_'+name+'_l2m0'] = r
    for name,r in summary['eccentric_plunges'].items():
        waves[name+'_l2m2'] = r
    for name,r in summary['higher_modes'].items():
        waves['ecc_'+name] = r
    assert len(waves)==15
    assert set(waves)=={p.stem for p in (DATA/'waveforms').glob('*.npz')}
    assert set(db)=={k.rsplit('_l',1)[0] for k in waves if '_l2' in k}
    for name,r in waves.items():
        real = name.endswith('m0')
        cfg = r['configuration']
        assert cfg['source']=='martel'
        close([cfg['dr'],cfg['sigma']], [.25,.4] if real else [.2,.2])
        key,mode = name.rsplit('_l',1)
        ell = int(mode[0])
        du,h = am.load_wf(name)
        assert (np.diff(du)>0).all() and np.isfinite(h).all() and du[-1]>850
        u0 = np.load(DATA/'waveforms'/(name+'.npz'))['u_peak_h']
        close(u0,r['u_peak_h'])
        for t in (100,200,400,600):
            close(abs(h[np.argmin(abs(du-t))]), r[f'h_at_{t}M'],atol=1.e-19)
        tp = tail_fit.extract_clean_tail(du,h,real,ell)
        for j,k in [('h_peak','h_peak'),('p_t','p_tail_free'),('c_t','c_tail_free'),
                    ('A200','A200'),('t_cross','t_cross_strain_M'),
                    ('Aq15','Aq15'),('pq15','pq15'),('phi_t','phi_t')]:
            close(tp[j], r[k],rtol=2.e-5,atol=1.e-13)
        if ell==2:
            for field in tp:
                close(tp[field],db[key][field],rtol=2.e-5,atol=1.e-13)
    print("Refit all 15 A6 waveforms.")


def controls(dets):
    angles = 2*np.pi*np.arange(3)/3
    F = np.sin(np.pi/3)*np.column_stack([np.cos(angles),np.sin(angles)])
    close(F.T@F,9./8*np.eye(2))
    for name,d in dets.items():
        close(d.network_snr_factor**2,1.125 if name.endswith('-tri') else 1.)
    ctrl = read("review_controls")
    old = json.loads((DATA/'posted_controls.json').read_text())['clean_tail_params']
    for key,row in ctrl['ET_cryo_20_180'].items():
        value = row['posted']/abs(math.cos(old[key]['phi_t']))/math.sqrt(2.)
        close(value,row['corrected_only'],rtol=2.e-5)
    for row in ctrl['LISA_capture_1500000'].values():
        close(row['tighter_xtol']['crit_simplex'],row['new_fit_old_cov']['rho_crit_1sigma'],rtol=.0005)
    diag = read('diagnostics')
    close(*diag['white_noise'].values())
    close(*diag['etd_burst'].values(),rtol=1.e-5)
    assert max(r['relative_change'] for r in diag['fit_check'].values())<1.e-5
    rotations = [v for d in diag['phase_rotation_max_rel'].values()
                 for k in d.values() for v in k.values()]
    assert max(rotations)<1.e-5
    for cases in diag['methods'].values():
        for row in cases.values():
            for alg,vals in row.items():
                for k,v in vals.items():
                    close(row['fast'][k],v,rtol=1.e-7 if alg=='dense' else .001)
    print('Response, optimizer and covariance checks passed. Maximum rotation change',max(rotations))


def check_masses(m,dets):
    metric = 'DL_TD12_5_Mpc'
    db = m['clean_tail_params']
    for name,det in dets.items():
        if name=='ET-D':
            continue
        for key in am.KEYS:
            win = m['best'][name][key]
            scan = m['mass_scan'][name][key]
            first = sorted(scan.values(),key=lambda r:-r[metric])[:3]
            for field in ('top3_check_2880','top3_check_5760'):
                assert {r['M_det'] for r in win[field]}=={r['M_det'] for r in first}
            best = max(win['top3_check_5760'],key=lambda r:r[metric])
            assert best['M_det']==win['M_det']
            close(best[metric],win[metric])
            assert 0 < win['DL_fixed_QNM_5_Mpc'] <= win[metric]
            close(win['DL_sp05_Mpc'],.5*win[metric]/win['sig_p_at_rho5'])
    # Cross-check headline values directly by forming the one-Mpc signal.
    for dn,k in [('ET-10km-cryo-tri','capture_n1'),('ET-10km-cryo-tri','ecc_e0.95'),
                 ('ET-10km-cryo-tri','ecc_e0.9'),('ET-D-tri','rad_D400'),
                 ('CE-40km','capture_n1'),('LISA','rad_D400'),('LISA','capture_n1')]:
        r = m['best'][dn][k]
        tp = db[k]
        M = r['M_det']
        t,L = am.record(dets[dn],M,tp['t_cross'],850.,r['N'])
        h = am.strain_scale(M,1.,mode='20' if k.startswith('rad') else '22')*tail_fit.tail(t,tp)
        close(L.snr(h)/5,r[metric])
    print("Checked selected masses and replayed seven SNR calculations.")


def check_spectroscopy(m,dets):
    b = read('spectroscopy')
    cases = []
    changes = []
    for dn in detkeys:
        for key in am.KEYS:
            for ts in ['30','50']:
                row = b['best'][dn][key][ts]
                assert row['M_det']==m['best'][dn][key]['M_det'] and row['ts']==int(ts)
                cases.append(row)
                a,bfine = (row['midpoint'][str(n)]['tail_only'] for n in row['finest_pair'])
                for name in ['rho_crit_1sigma','rho_crit_M_fixed_spin']:
                    if name in a:
                        changes.append(abs(a[name]/bfine[name]-1.))
    assert len(cases)==50 and max(changes)<.01
    print("Maximum final midpoint change at the 50 selected cases",max(changes))
    for masses in b['other_masses'].values():
        for subset in masses.values():
            cases.extend(subset.values())
    for row in cases:
        n1,n2 = row['finest_pair']
        assert n2>=14080 and n2==2*n1
        close(sorted(row['midpoint'][str(n)]['tail_only']['rho_crit_1sigma'] for n in (n1,n2)),
              row['range_crit'])
        for grids in (row['midpoint'],row['inclusive']):
            for models in grids.values():
                for fit in models.values():
                    assert fit['last_step']<5.e-10
                    for pair,metric in [('M_chi','1sigma'),('omega_gamma','omega_gamma')]:
                        s = np.array(fit['sigma_'+pair+'_at_unit_snr'])
                        d = np.abs(fit['shifts_'+pair])
                        close(np.min(s/d),fit['rho_crit_'+metric])
    for name,key in [('ET-D-tri','rad_D400'),('LISA','capture_n1'),('LISA','ecc_e0.9')]:
        r = b['best'][name][key]['50']
        n = r['finest_pair'][-1]
        t,L = am.record(dets[name],r['M_det'],50.,800.,n)
        fit = spec.biases(dets[name],t,L,m['clean_tail_params'][key],key,fix_spin=True)['tail_only']
        saved = r['midpoint'][str(n)]['tail_only']
        for field in fit:
            if field.startswith('rho_crit'):
                close(fit[field],saved[field],rtol=1.e-5)
    print("Checked",len(cases),"bias sequences and replayed three fine-grid thresholds.")


def extra_sampling():
    spec = read('spectroscopy')
    vals = []
    endpoint_changes = []
    for dn,masses in read('refinement').items():
        for M,grp in masses.items():
            for key,r in grp.items():
                win = spec['best'][dn][key]['50']
                if str(win['M_det'])==M:
                    row = win
                else:
                    row = spec['other_masses'][dn].get(M,{}).get(key)
                if row is not None:
                    close(row['midpoint']['14080']['tail_only']['rho_crit_1sigma'],
                          r['midpoint']['14080']['rho_crit_1sigma'],rtol=1.e-6)
                elif (dn,M,key)!=('LISA','375000','rad_D400'):
                    raise ValueError('Unexpected mass in refinement')
                a = r['midpoint']['14080']['rho_crit_1sigma']
                b = r['denser_freq']['14080']['rho_crit_1sigma']
                vals.append(abs(b/a-1.))
                endpoint_changes.append([abs(r['inclusive'][n]['rho_crit_1sigma']/
                                         r['midpoint'][n]['rho_crit_1sigma']-1)
                                         for n in ('14080','28160')])
                for grid in ('inclusive','midpoint'):
                    assert r[grid]['28160']['rho_crit_1sigma']>0
    assert len(vals)==9 and max(vals)<.0001
    print("Maximum endpoint changes at 14,080 and 28,160",np.max(endpoint_changes,axis=0))
    print("Maximum relative change on doubling frequency resolution at 14,080 samples",max(vals))


def main():
    for path in DATA.rglob('*.json'):
        finite(json.loads(path.read_text()))
    m = read('measurability_results')
    dets = am.make_detectors()
    source_and_waveforms(m['clean_tail_params'])
    controls(dets)
    check_masses(m,dets)
    check_spectroscopy(m,dets)
    extra_sampling()
    for r in read('exact_bayesian_evidence').values():
        for end in ('grid_half','phase_half'):
            assert abs(r['lnB_tail_freeDS']-r['lnB_tail_freeDS_'+end])<.01
    print("Saved numerical checks passed.")


if __name__=='__main__':
    main()
