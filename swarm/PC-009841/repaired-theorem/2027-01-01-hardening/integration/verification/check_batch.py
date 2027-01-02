"""Compare two ideal finite tables at the headline critical point.

Call score_row once per mask with all coefficients. For degree zero the
C++ series and Python scaling both operate prefix by prefix. For higher
degrees this comparison concerns the full row (same algebra, with a
possible extra reduction-order caveat). No assumptions on PRNG.
"""
from fractions import Fraction as F
from pathlib import Path
import sys
import numpy as np
if not __debug__:
    raise RuntimeError("Assertions are required")
package=Path(__file__).resolve().parents[1]/'numerical'
DATA=package/'data'
sys.path.insert(0,str(package/'code'))
from math import comb
from common import reference_counts
from closed import Reject,score_row,all_scores

def check(rep):
    m,k,v,N=16,8,2.,76
    R=np.load(DATA/'frames.npz')[f'm{m}_rep{rep}'][:,:k]
    B=reference_counts(m,k,v,N)
    masks=np.bitwise_count(np.arange(1<<m))
    for d,W in all_scores(R,N).items():
        sampler=Reject(R,v,N,d)
        # Ideal proposals: b followed by normalized size weights and
        # uniform subset versus per-mask reference_counts.
        assert sum(map(F,sampler.b))<=1
        den=[sum(map(F,row)) for row in sampler.h]
        e=total=F(0)
        worst=0
        count=0
        for h in range(m+1):
            which=np.flatnonzero(masks==h)
            n=comb(m,h)
            assert len(which)==n
            A=np.array([score_row(sampler.D,k,int(s),N,d) for s in which])
            D=np.abs(np.clip(A,0,m)-np.clip(W[which],0,m))
            assert np.isfinite(D).all()
            count+=np.count_nonzero(D)
            worst=max(worst,D.max())
            for j,y in enumerate(D.max(axis=0)):
                a=F(sampler.b[j])*F(sampler.h[j,h])/den[j]
                b=n*F(B[h,j])
                # Both arrays are clipped, and the grid's M=m=16.
                # A nextafter upward bounds the exact difference of doubles.
                g=F(float(np.nextafter(y,np.inf))) if y else F(0)
                e+=abs(a-b)+min(a,b)*g/m
                total+=b
        assert total<=1
        # Add the reject outcome. TV per trial <= the l1 error of
        # accepted subprobabilities. Couple at most sampler.tries times.
        print('rep,d',rep,d,'distinct',count,'max score discrepancy',worst,
              'TV upper',float(e*sampler.tries)*1.000001,flush=True)
        if d==0:
            assert F(worst)<=F(2219,10**15) and e*sampler.tries<F(204,10**14)
        else:
            assert count==0 and e*sampler.tries<F(256,10**16)
if __name__=='__main__':
    for rep in range(6):
        check(rep)
