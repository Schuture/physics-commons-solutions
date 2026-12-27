"""Render the report tables from saved results. Use --write to refresh in place."""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DATA = HERE/'data'
RESULTS = DATA/'results'


def read(key):
    return json.loads((RESULTS/(key+'.json')).read_text())


def tab(header, rows):
    def line(values):
        return '| '+' | '.join(map(str,values))+' |'
    return '\n'.join([line(header),line(['---']+['---:']*(len(header)-1)),
                      *[line(r) for r in rows]])


def f(x,digits=3):
    return format(x,f'.{digits}g') if x is not None else '—'


names = {'ET-D-tri':'ET-D','ET-10km-cryo-tri':'ET cryo','CE-40km':'CE',
         'CE-40km-LF':'CE-LF','A+':'A+','LISA':'LISA'}
labels = {'ecc_e0.9':'e=0.9','ecc_e0.95':'e=0.95','capture_n1':'Capture',
          'rad_D100':'D100','rad_D400':'D400'}
detkeys = ['ET-D-tri','ET-10km-cryo-tri','CE-40km','CE-40km-LF','LISA']


def source_tables(s,db):
    flux = s['circular_flux']
    out = {}
    out['flux'] = tab(['Source','Mode','Spacing','Width','Flux','Offset from FD'],
        [[('Posted' if r['source']=='posted' else 'A6'),str(r['ell'])*2,r['dr'],r['sigma'],
          f(r['flux'],7),f"{r['fractional_change']*100:+.3f}%"] for r in flux])
    out['resolution'] = tab(['e=0.9 run','Peak','Modulus at 200','Modulus at 400','Fitted A₂₀₀','Crossover'],
        [[lab,*[f(row[k],6) for k in ['h_peak','h_at_200M','h_at_400M','A200','t_cross']]]
         for lab,row in zip(['Posted (0.25, 0.4)','A6 (0.25, 0.4)','A6 (0.2, 0.2)','A6 (0.125, 0.2)'],
                            s['ecc_e0.9'].values())])
    out['catalogue'] = tab(['Trajectory','Peak','A₂₀₀','Numerical modulus at 200','c','p','Crossover','Tail / peak at crossing'],
        [[k,f(row['h_peak'],5),f(row['A200'],4),f(row['h200_num'],4),f(max(0.,row['c_t']) if row['c_t']>1.e-6 else 0.,4),
          f"{row['p_t']:.3f}",f(row['t_cross'],5),f(row['A_cross_over_peak'],4)]
          for k,row in db.items()])
    return out


def control_tables(control,db):
    out = {}
    c = control['ET_cryo_20_180']
    out['control'] = tab(['Trajectory','Posted','Full envelope','Analytic rescaling'],
        [[labels[k],*[f(r[j],6) for j in ['posted','corrected_only','analytic']]]
          for k,r in c.items()])
    out['optimizer'] = tab(['Samples','Original simplex','Tighter simplex','Cartesian fit'],
        [[k,round(r['posted_method']['crit_simplex']),round(r['tighter_xtol']['crit_simplex']),
          round(r['new_fit_old_cov']['rho_crit_1sigma'])]
         for k,r in control['LISA_capture_1500000'].items()])
    dn = 'ET-10km-cryo-tri'
    out['steps'] = tab(['Trajectory','Response only, 180','A6, 180','A6, 1,440 midpoints'],
        [[labels[k],f(r['corrected_only'],5),f(db['original_grid_180'][dn][k]['DL_TD12_5_Mpc'],5),
          f(db['mass_scan'][dn][k]['20']['DL_TD12_5_Mpc'],5)] for k,r in c.items()])
    return out


def horizons(db):
    best = db['best']
    out = {}
    def cell(r):
        return f(r['DL_TD12_5_Mpc'],4)+f" ({r['M_det']:,})"
    out['horizons'] = tab(['Detector',*labels.values()],
       [[names[dn],*[cell(best[dn][k]) for k in labels]] for dn in names])
    rows=[]
    for dn in ('ET-10km-cryo-tri','LISA'):
        for k in labels:
            r = best[dn][k]
            rows.append([names[dn]+' '+labels[k],*[f(r[j]) for j in
              ('DL_TD12_5_Mpc','DL_fixed_QNM_5_Mpc','rel_sig_A200_at_rho5',
               'sig_p_at_rho5','DL_sp05_Mpc','DL_free_c_sp05_Mpc')]])
    out['fisher'] = tab(['Case','D₅','D₅ after QNM projection','σ(A₂₀₀)/A₂₀₀ at SNR 5',
                         'σ(p) at SNR 5','D at σ(p)=0.5','Same, c free'], rows)
    return out


def evidence(e):
    return {'bayes':tab(['Detector','Mass','Mpc','SNR','ln B vs noise','ln B vs sinusoid',
                         'Δ ln L','Posterior p','Fisher σ(p)'],
        [[names[dn],f"{r['M_det']:,.0f}",r['DL_mpc'],f(r['rho_window'],4),f(r['lnB_tail_noise'],5),
          f(r['lnB_tail_freeDS'],4),f(r['dLL_tail_vs_freeDS'],4),
          f(r['post_p_mean'],4)+' ± '+f(r['post_p_std']),f(r['fisher_p_std'])]
         for dn,r in e.items()])}


def bias(b):
    out = {}
    def pair(row,metric='rho_crit_1sigma'):
        a,b = sorted(row['midpoint'][str(n)]['tail_only'][metric] for n in row['finest_pair'])
        def show(x):
            return format(x,',.0f' if x>=1000 else ',.1f')
        if show(a)==show(b):
            return show(a)
        return show(a)+'–'+show(b)
    rows = []
    for dn in detkeys:
        for key in labels:
            row = b['best'][dn][key]
            r,s = row['30'],row['50']
            radial = key.startswith('rad')
            rows.append([names[dn]+' '+labels[key],f"{s['M_det']:,}",pair(r),pair(s),
                         pair(r,'rho_crit_M_fixed_spin') if radial else '—',
                         pair(s,'rho_crit_M_fixed_spin') if radial else '—'])
    out['bias'] = tab(['Case','Mass','30M','50M','30M, spin fixed','50M, spin fixed'],rows)
    return out


def robustness(db,bias_data,diagnostics):
    rows = []
    for dn in ('ET-10km-cryo-tri','CE-40km','LISA'):
        for key in ('rad_D400','capture_n1','ecc_e0.9'):
            r = db['best'][dn][key]
            M = r['M_det']
            wall = diagnostics['sensitivities'][dn][key]['wall_distances']
            drift = db['mass_scan'][dn][key][str(M)]['DL_noP2_5_Mpc']
            rows.append([names[dn]+' '+labels[key],f(wall['baseline']),f(wall['wall_1e15']),
                         f(wall['raise_flow']),f(drift),f(r['DL_hann850_5_Mpc']),f(r['DL_hann_5_Mpc'])])
    out = {'stress':tab(['Case','Baseline','Wall ×1,000','Raised cutoff','Drift removed',
                         'Hann 850','Hann 2,000'],rows)}
    rows = []
    for dn,M,key in [('ET-D-tri',None,'rad_D400'),('ET-D-tri',50,'rad_D400'),
                     ('ET-D-tri',None,'capture_n1'),('LISA',None,'rad_D400'),
                     ('LISA',None,'capture_n1'),('LISA',1500000,'capture_n1'),
                     ('LISA',None,'ecc_e0.9'),('LISA',450000,'ecc_e0.9')]:
        win = bias_data['best'][dn][key]['50']
        entry = win if M in (None,win['M_det']) else bias_data['other_masses'][dn][str(M)][key]
        def shown(grid,n):
            if str(n) not in grid:
                return '—'
            x = grid[str(n)]['tail_only']['rho_crit_1sigma']
            return format(x,',.0f' if x>=1000 else ',.1f')
        rows.append([names[dn]+' '+labels[key],f"{entry['M_det']:,}",
                     *[shown(entry['inclusive'],n) for n in (220,880)],
                     *[shown(entry['midpoint'],n) for n in (880,1760,3520,7040,14080)]])
    out['sampling'] = tab(['Case','Mass','220 incl.','880 incl.','880 mid.','1,760','3,520','7,040','14,080'],rows)
    return out


def endpoints(data):
    rows = []
    for dn,masses in data.items():
        for mass,group in masses.items():
            for k,g in group.items():
                row = [names[dn]+' '+labels[k],f"{int(mass):,}"]
                for grid,n in (('inclusive',14080),('inclusive',28160),
                               ('midpoint',14080),('midpoint',28160)):
                    x = g[grid][str(n)]['rho_crit_1sigma']
                    row.append(format(x,',.0f' if x>=1000 else ',.1f'))
                rows.append(row)
    return {'endpoints':tab(['Case','Mass','14,080 incl.','28,160 incl.',
                             '14,080 mid.','28,160 mid.'],rows)}


def all_tables():
    db = read('measurability_results')
    b = read('spectroscopy')
    return {**source_tables(read('source_checks'),db['clean_tail_params']),
            **control_tables(read('review_controls'),db),**horizons(db),
            **evidence(read('exact_bayesian_evidence')),**bias(b),
            **robustness(db,b,read('diagnostics')),**endpoints(read('refinement'))}


def machine_summary():
    db,b,src = map(read,['measurability_results','spectroscopy','source_checks'])
    rows = {}
    for dn in names:
        rows[dn] = {}
        for key in labels:
            best = db['best'][dn][key]
            r = dict(M_det_Msun=best['M_det'],D5_Mpc=best['DL_TD12_5_Mpc'])
            if dn in detkeys:
                for start in ('30','50'):
                    rec = b['best'][dn][key][start]
                    r['rho_crit_'+start] = rec['range_crit']
                    if key.startswith('rad'):
                        r['fixed_spin_'+start] = sorted(
                            rec['midpoint'][str(n)]['tail_only']['rho_crit_M_fixed_spin']
                            for n in rec['finest_pair'])
            rows[dn][key] = r
    return {'circular_22_production':src['circular_flux'][2]['flux'],
            'definition':('Sampled maxima at fixed detector-frame mass. Distances use the '
                          'post-crossover envelope and SNR 5. Bias ranges span the two finest '
                          'midpoint grids for tail omission starting at 30M or 50M. '
                          'rho_crit uses separate mass and spin marginal errors in a shifted '
                          '220 fit. For m=0 this is a comparison convention. fixed_spin uses '
                          'the Schwarzschild mass-only model. All use the fitted-window SNR.'),
            'by_detector':rows}


def main():
    path = HERE/'solution.md'
    src = path.read_text()
    for name,body in all_tables().items():
        start = '<!--'+name+'-->'
        stop = '<!--/'+name+'-->'
        if '--write' in sys.argv:
            assert src.count(start)==1
            pattern = start+'.*?'+stop if stop in src else start
            src = re.sub(pattern,lambda m:start+'\n'+body+'\n'+stop,src,flags=re.S)
        elif '--check' in sys.argv:
            if start+'\n'+body+'\n'+stop not in src:
                raise ValueError('Table differs from saved results: '+name)
        else:
            print(name,body,sep='\n')
    if '--write' in sys.argv:
        path.write_text(src)
        target = HERE/'result.json'
        result = json.loads(target.read_text())
        result['numerical_summary'] = machine_summary()
        target.write_text(json.dumps(result,indent=2,ensure_ascii=False,allow_nan=False)+'\n')
    elif '--check' in sys.argv:
        if json.loads((HERE/'result.json').read_text())['numerical_summary']!=machine_summary():
            raise ValueError("Numerical summary differs from saved results")


if __name__=='__main__':
    main()
