"""Check the complete equal-pair level polynomials for the highest-order run.

Compare with the two-variable Fourier PDE in fourier.py using exact integer
interpolation. Run as a separate process. No argument changes the proof files.
"""
import fourier as f
import radial
from math import prod
import time

def check(ell,K):
    C,p,T=radial.levels(ell,K,False)
    assert C>0 and sorted(p)==sorted(f.factors(ell))
    d=len(p)
    n=0
    pairs=[(m,h) for m in range(0,K+1,2) for h in range(ell+m,max(0,ell-m)-1,-2)]
    assert set(pairs)=={(m,h) for m in T for h in T[m]}
    assert all(len(T[m][h][0])==d+1 and len(T[m][h])==1 for m,h in pairs)
    for D in range(2000,2000+d+2):
        coefficients=f.solution(D,ell)
        assert len(coefficients)==len(pairs)
        Q=prod(2*D+t for t in p)
        w=f.quotient(f.denominator(D,ell),Q)
        S=[D**i for i in range(d+1)]
        for (m,h),v in zip(pairs,coefficients):
            assert v*C==w*f.dot(S,T[m][h][0]),(ell,D,m,h)
            n+=1
    return n,len(pairs)*(d+1)

if __name__=='__main__':
    f.K=52
    t=time.monotonic()
    points=coeffs=0
    for j in reversed(range(0,50,2)):
        a,b=check(j,f.K)
        points+=a;coeffs+=b
        print('PASS spin',j,'all even levels through 52',a,'value checks',b,'coefficients',
              'seconds since start',round(time.monotonic()-t,2),flush=True)
    print('PASS all 25 even spins,',points,'values and',coeffs,'coefficients')
