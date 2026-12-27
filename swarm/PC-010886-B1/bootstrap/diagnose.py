"""Check the local signs in the unsuccessful high-order searches (untrusted)."""
import json,sys
from fractions import Fraction as Q
import precision as P
import numpy as np
import refine
from numpy import longdouble as wide
from pathlib import Path

def contract(sample,w):
    # Exact pullback rounded to a normalized double-double vector here.
    k=len(w)
    B=np.zeros((2,k,k))
    B[0,:,0]=[float(v) for v in w]
    B[1,:,0]=[float(v-Q(float(v))) for v in w]
    F=refine.times(sample,B)[:,0]
    N=abs(sample[0])@abs(B[0,:,0])
    return F,N
if __name__=="__main__":
    for path in sys.argv[1:]:
        print(Path(path).name,flush=True)
        row=json.load(open(path))
        w=[Q(u,v) for u,v in row['weights'][0]]
        a,b,k,M=(row[u] for u in ('a','b','k','M'))
        for l,low,high in [(0,3.862,3.867),(16,17.025,17.029)]:
            for p in [a,(a+b)//2,b]:
                x=np.linspace(low,high,321,dtype=wide)
                S=P.raw(l,x,p,k,M)
                F,N=contract(S,w)
                i=F.argmin()
                print(l,p,'position %.9f minimum %.8g relative %.8g'%(x[i],F[i],F[i]/N[i]),flush=True)

        if Path(path).name=='w11_k43.json':
            from numpy.polynomial import chebyshev as ch
            import highwide
            l,lo,hi=16,17,22
            t=(highwide.cosines(k+10)+1)/2
            d=1/(t/(lo+4)+(1-t)/(hi+4))-4
            C=P.cheb(contract(P.raw(l,d,a,k,M),w)[0])
            v=2/(1/(lo+4)-1/(hi+4))*(1/(wide('17.0271125')+4)-1/(hi+4))-1
            V=ch.chebval(v,C)
            grid=np.cos(np.arange(1601)*np.pi/1600)
            val=ch.chebval(grid,C.astype(float))
            print('spin 16 chart 17..22 grid',val.min(),'off grid',V,flush=True)
            assert val.min()>0>V
