"""Use earlier *numerical data only* to exercise the two-factor bound near a putative gap."""
import os
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import numpy as np

def distance(e,lo,hi):
    j=np.searchsorted(lo,e)
    return np.maximum(0,np.minimum(np.r_[lo,np.inf][j]-e,e-np.r_[-np.inf,hi][j]))

def run(fname):
    data=np.load(fname)
    d=int(data['d'])
    delta=float(data['delta'])
    lam=float(data['lam_c'])
    V=data['V']
    assert max(abs(V))<=1.0000001
    Q=delta/d*(1.-V)
    lo=data['al']/lam+delta/d
    hi=data['be']/lam+delta/d
    S=1+delta-(d-2)*lo[0]
    assert (1-delta<=S<=1+delta) and lo[-1]>S
    # Exact for this finite interval model modulo rounding: smallest sum of
    # distances occurs at an endpoint (or along a flat segment).
    end=np.r_[0,lo[lo<S],hi[hi<S],S]
    sample=np.r_[end,S-end]
    mind=np.min(distance(sample,lo,hi)+distance(S-sample,lo,hi))
    # Integrate by midpoint quadrature separately on all pieces between corners.
    jump=np.r_[lo,hi,.5*(hi[:-1]+lo[1:])]
    breaks=np.unique(np.r_[0,S,S/2,jump,S-jump])
    breaks=breaks[(breaks>=0)&(breaks<=S)]
    def quad(n):
        dx=np.diff(breaks)/n
        x=breaks[:-1,None]+dx[:,None]*(np.arange(n)+.5)
        D=distance(x,lo,hi)+distance(S-x,lo,hi)
        wt=np.sqrt(np.minimum(x,S-x))
        return (dx[:,None]*D*wt).sum()/(np.sqrt(2)/3*S**1.5)
    A=quad(8)
    B=quad(64)
    limit=3/np.sqrt(2)/S**1.5*(5*np.pi/8)*2*np.mean(Q**2)
    print(fname.name,'cell side (wavelengths at supplied test energy) %.4f'%(len(V)*float(data['h'])*np.sqrt(lam)/(2*np.pi)))
    print('    first-factor bottom %.6g, S %.6g, pair minimum %.8g, quadrature(8,64) %.8g %.8g, bound %.8g'%(lo[0],S,mind,A,B,limit))
    print('    seed stored all-factor interval distance scaled %.9g'%(data['r']/lam))
    assert 0<mind<=B<=limit
    assert float(data['r'])/lam<=mind+1.e-12
    assert abs(B-A)<1.e-3*B

if __name__=='__main__':
    root=Path(__file__).resolve().parents[2]/'files/seed/attempt-A/scripts'
    for fn in sorted(root.glob('cert_*.npz')): run(fn)
    print('PASS')
