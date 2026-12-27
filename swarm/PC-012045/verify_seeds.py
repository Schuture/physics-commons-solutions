"""Re-solve selected 96 by 96 dimer points from other initial conditions.

Compare two distinct initial R vectors and a start using R and Lambda from
the companion Hund setting or subtraction. The solver retains its usual
fallback from the first root search to Levenberg-Marquardt. Record failed
attempts rather than accepting their signs.
"""
import json
from pathlib import Path
import numpy as np
from solvers import solve_risb
from models import make_kgrid_2d_irred, build_hk_ba_2d, local_h0_ba
from scipy.special import expit

HERE = Path(__file__).resolve().parent


def main():
    data = json.loads((HERE/'risb_comparison.json').read_text())
    refs = {(r['U'],r['J'],r['dc_mode']):r for r in data['rows']
            if r['nk']==96 and r['beta']==145. and r['model']=='L'}
    attempts = []
    for key, other in [
        ((3.,0.,'none'),(3.,.75,'none')),
        ((3.,.75,'none'),(3.,0.,'none')),
        ((4.,1.,'none'),(5.,1.,'none')),
        ((5.,1.,'none'),(4.,1.,'none')),
        ((3.7,.6,'none'),(3.7,.6,'hf_sc')),
        ((3.7,.6,'hf_sc'),(3.7,.6,'none')),
        ((4.,.8,'none'),(4.,1.,'none')),
        ((3.,0.,'hf_sc'),(3.,0.,'none')),
        ((3.,.75,'hf_sc'),(3.,.75,'none')),
        ((4.,1.,'hf_sc'),(4.,1.,'none')),
        ((5.,1.,'hf_sc'),(5.,1.,'none')),
    ]:
        u,j,dc = key
        ref, alt = refs[key], refs[other]
        for label, start in [
            ('weak',dict(R_init=[.98,.95,.98,.95])),
            ('strong',dict(R_init=[.78,.65,.78,.55])),
            ('companion',dict(R_init=alt['R'],Lam_init=alt['Lam'])),
        ]:
            p = data['parameters']['L']
            r = solve_risb(p,u,j,nk=96,beta=145.,dc_mode=dc,tol=1.e-9,max_iter=12,
                           **start)
            accept = r['converged'] and r['err']<1.e-8
            row = dict(key=key, companion=other, label=label, start=start, err=r['err'],
                       accepted=accept, reference=ref['eM_phys'])
            if accept:
                kx,ky,w = make_kgrid_2d_irred(96)
                R = np.array(r['R'])
                hop = build_hk_ba_2d(p,kx,ky)-np.diag(local_h0_ba(p))
                h = R[:,None]*hop*R[None,:]+np.diag(np.array(r['Lam'])-r['mu'])
                eg = np.linalg.eigvalsh(h[:,:2,:2])[:,0]
                ng = 2*w @ expit(-r['beta']*eg)
                bound = r['eM_phys'] + 4*p['t1z']-8*p['t2z']
                row.update(edge_bound=bound, max_even_lower=float(eg.max()),
                           n_orb_ba=r['n_orb_ba'], nd_imp_ba=r['nd_imp_ba'],
                           e_emb=r['e_emb'])
                row.update(D=r['eM_phys'], difference=r['eM_phys']-ref['eM_phys'],
                           n_even_lower=ng, R=r['R'], Lam=r['Lam'],
                           mu=r['mu'], mu_emb=r['mu_emb'])
            attempts.append(row)
            print(key, label, 'residual',r['err'], 'difference',row.get('difference'), flush=True)
    (HERE/'seed_checks.json').write_text(json.dumps(attempts,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
