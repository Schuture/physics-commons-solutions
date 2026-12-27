"""Independent endpoint and quadrature refinements for review cases.

Use the same fitted interval [50,800] and waveform fits as spectroscopy.py.
The 375000 LISA point is a near tie for the radial D400 distance.
"""
import json
from pathlib import Path

import analyze_measurability as am
from spectroscopy import biases


def refine(dets,db):
    cases = [
        ('ET-D-tri',52,['rad_D400']),
        ('LISA',150000,['capture_n1','ecc_e0.9','ecc_e0.95']),
        ('LISA',350000,['rad_D400']),
        ('LISA',375000,['rad_D400']),
        ('ET-D-tri',50,['rad_D400']),
        ('LISA',450000,['ecc_e0.9']),
        ('LISA',1500000,['capture_n1'])]
    results = {}
    for name,M,keys in cases:
        det = dets[name]
        group = {}
        grids = [('midpoint',14080,True,1), ('denser_freq',14080,True,2),
                 ('inclusive',14080,False,1), ('inclusive',28160,False,1),
                 ('midpoint',28160,True,1)]
        for label,n,mid,q in grids:
            t,L = am.record(det,M,50.,800.,n,midpoint=mid,refine=q)
            for key in keys:
                r = biases(det,t,L,db[key],key,fix_spin=True)['tail_only']
                group.setdefault(key,{}).setdefault(label,{})[str(n)] = r
        results.setdefault(name,{})[str(M)] = group
        for k,g in group.items():
            print(name,M,k,[(label,n,round(g[label][str(n)]['rho_crit_1sigma'],4))
                               for label,n,_,_ in grids],flush=True)
        am.save('refinement',results)
    return results


def update_pair(row):
    row['finest_pair'] = sorted(map(int,row['midpoint']))[-2:]
    pair = [row['midpoint'][str(i)]['tail_only']['rho_crit_1sigma']
            for i in row['finest_pair']]
    row['range_crit'] = sorted(pair)
    row['relative_change'] = abs(pair[0]/pair[1]-1)


def tighten(data,db):
    """One additional pass at the sampled maxima, up to 56,320 points."""
    dets = am.make_detectors()
    for dn,cases in data['best'].items():
        for key,starts in cases.items():
            for row in starts.values():
                a,b = [row['midpoint'][str(n)]['tail_only'] for n in row['finest_pair']]
                change = max(abs(a[m]/b[m]-1) for m in
                             ('rho_crit_1sigma','rho_crit_M_fixed_spin') if m in a)
                n = row['finest_pair'][-1]*2
                if change<=.01 or n>56320:
                    continue
                det = dets[dn]
                t,L = am.record(det,row['M_det'],row['ts'],800.,n)
                row['midpoint'][str(n)] = biases(det,t,L,db[key],key,fix_spin=True)
                update_pair(row)
                print('Additional grid',dn,key,row['ts'],n,row['range_crit'],flush=True)


def merge(extra):
    """Include the extra grids in the quoted pairs, without duplicate weights."""
    data = json.loads((Path(am.OUT_DIR)/'spectroscopy.json').read_text())
    for dn,masses in extra.items():
        for M,group in masses.items():
            for key,grids in group.items():
                row = data['best'][dn][key]['50']
                if row['M_det']!=int(M):
                    row = data['other_masses'][dn].get(M,{}).get(key)
                if row is None:
                    # Keep the 375k comparison point in refinement.json only.
                    assert (dn,int(M),key)==('LISA',375000,'rad_D400')
                    continue
                for label in ('midpoint','inclusive'):
                    for n,fit in grids[label].items():
                        if n in row[label]:
                            ref = row[label][n]['tail_only']['rho_crit_1sigma']
                            assert abs(fit['rho_crit_1sigma']/ref-1)<1.e-6
                        else:
                            row[label][n] = {'tail_only':fit}
                update_pair(row)
    db = json.loads((Path(am.OUT_DIR)/'measurability_results.json').read_text())['clean_tail_params']
    tighten(data,db)
    am.save('spectroscopy',data)


if __name__=='__main__':
    db = json.loads((Path(am.OUT_DIR)/'measurability_results.json').read_text())['clean_tail_params']
    merge(refine(am.make_detectors(),db))
