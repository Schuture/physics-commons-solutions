"""Direct run-0 checks of random end states behind the numerical review.

The default covers every trial for the three PACE works singled out in the
review, plus both ACE potentials on all eight standalone H facets. Use --all
for every pool. Screening does not affect which stored results are checked.
"""
import argparse
import csv
import time

import numpy as np
from prepare_cells import DATA, POTS, cellfile
from recheck_energies import single_points, check
from run_plan import records
from search import POOLS


def featured(r):
    if r['label'].startswith('F'):
        return r['pot'] in POTS[:2]
    if r['pot']!='pace':
        return False
    n={'G0':15,'G2':11,'G5':20}.get(r['label'])
    if n is None:
        return False
    return r['n_h']=={'G':n,'L':n//2,'U':n-n//2}[r['branch']]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--all',action='store_true')
    ap.add_argument('--save',action='store_true')
    args=ap.parse_args()
    t=time.process_time()
    rows=[]
    plan=[r for r in records() if args.all or featured(r)]
    for pot in POTS:
        pool=[r for r in plan if r['pot']==pot]
        if not pool:
            continue
        engine,evaluate=single_points(pot)
        try:
            for rec in pool:
                key=rec['key']
                with np.load(cellfile(rec['label'],pot)) as c:
                    nfe,box=len(c[rec['branch']]),c['box']
                with np.load(POOLS/(key+'.npz')) as p:
                    assert len(p['energy'])==rec['starts']
                    for j,(x,e,f) in enumerate(zip(p['final'],p['energy'],p['fmax'])):
                        r=check(key,'random',box,x,nfe,e,evaluate)
                        r.update(index=j,fmax_stored_eVA=f,difference_force_eVA=r['max_component_eVA']-f)
                        assert abs(r['difference_force_eVA'])<1.e-5,(key,j,r)
                        rows.append(r)
        finally:
            engine.close()
        print(pot,len(pool),'pools checked',flush=True)
    print(len(rows),'end states, maximum absolute differences in energy (eV) and force (eV/Å)',
          max(abs(r['difference_eV']) for r in rows),max(abs(r['difference_force_eVA']) for r in rows))
    print('CPU seconds',round(time.process_time()-t,2))
    if args.save:
        name='all_random_single_points.csv' if args.all else 'review_single_points.csv'
        with (DATA/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
            w.writeheader()
            w.writerows(rows)


if __name__=='__main__':
    main()
