"""Small exact and floating point tests of pressure and boundary comparisons."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
from math import prod,log
from itertools import product,combinations
from fractions import Fraction as Q

def check(n,edges,core,pins,remote):
    states=tuple(product((-1,1),repeat=n))
    base=np.array([prod((2+i%3 if s[x]==s[y] else 1) for i,(x,y) in enumerate(edges)) for s in states],dtype=np.int64)
    Z=base.sum()
    assert max(base)*7**n*2**n<2**63
    polynomial=[sum(int(w) for s,w in zip(states,base) if s.count(-1)==m) for m in range(n+1)]
    roots=np.roots(polynomial)
    residual=np.max(abs(abs(roots)-1))
    assert residual<1.e-9
    for h in [1.+.5j,.25+1.2j,.003+4.j]:
        z=np.exp(-2*h)
        assert np.real(np.mean((roots+z)/(roots-z)))>0
    def calc(U,x,P):
        w=np.array([int(b)*(x**sum(s[j]==1 for j in U))*int(all(s[j]==1 for j in P)) for s,b in zip(states,base)],dtype=np.int64)
        a=np.array([sum(s[j] for j in core) for s in states],dtype=np.int64)
        b=np.array([sum(s[j] for j in remote) for s in states],dtype=np.int64)
        z=int(w.sum())
        u=Q(sum(int(i)*int(m) for i,m in zip(w,a)),z)
        v=Q(sum(int(i)*int(m) for i,m in zip(w,b)),z)
        c=Q(sum(int(i)*int(j)*int(k) for i,j,k in zip(w,a,b)),z)-u*v
        return z,u,c
    print(n,'spins,',len(edges),'bonds')
    last=n
    for x in [2,3,4,6,7]:
        z,m,c=calc(core,x,[])
        def patch(P):
            y,u,d=calc(core,x,P)
            w=calc(core,1,P)[0]
            return Q(y,w)/Q(z,int(Z)),u-m,d
        top,a,d=patch(pins)
        parts=[patch([p]) for p in pins]
        assert 1<=top<=prod(j[0] for j in parts)
        assert 0<=a<=sum(j[1] for j in parts)
        assert 0<=d<=c and a<=last
        last=a
        h=log(x)/2
        assert h*a<=log(top)+1.e-12
        Y,U,C=calc(core+remote,x,[])
        assert h*C<=U-m+1.e-12
        print(' tilt',x,'pinned log cost %.8g vs %.8g, frozen-boundary derivative cost %.8g remote response %.8g'%(log(top),sum(log(j[0]) for j in parts),float(a),float(C)))
if __name__=='__main__':
    check(7,[(i,i+1) for i in range(6)],[2,3,4],[1,5],[0,6])
    check(8,[(j,j+4) for j in range(4)]+[(i,i+1) for i in range(7) if i!=3],[2,6],[1,5,3,7],[0,4])
