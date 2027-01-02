"""Read out the divided-difference contrast with actual phase pilot moments.
Diagnostics only. The pilot-cluster limit is the same as in pilot_moments.
This uses no nuisance inversion, just a binary test of the top even or odd column.
"""
import argparse
from itertools import product
from functools import cache
from fractions import Fraction as F
from math import prod
from mpmath import mp
from check_optics import show,visibility
from pilot_moments import moments,multiset
from split_law import E,level

def component(a,q,start):
    if a==0:return {(start,)*q:F(1)}
    return {tuple(i+start for i in x):F(y) for x,y in multiset(a+1,q,a).items()}

def construct(k,q,xi,zeta):
    i=q//2
    h=q-i
    scores={a:1+level(i,a,xi,zeta)+level(h,k-1-a,xi,zeta) for a in range(k)}
    e=max(scores.values())
    # Pick a balanced degree split among maximizers.
    a=min((t for t,v in scores.items() if v==e),key=lambda t:abs(2*t-k+1))
    b=k-1-a
    assert e==E(k,q,xi,zeta)
    A=component(a,i,0)
    B=component(b,h,a+1)
    C={}
    for (x,u),(y,w) in product(A.items(),B.items()):
        rest=x[1:]+y[1:]
        z=u*w*k/(x[0]-y[0])
        C[x[0],y[0],*rest]=z
        C[y[0],x[0],*rest]=-z
    assert all(sum(v*t[0]**r for t,v in C.items())==0 for r in range(k))
    assert sum(v*t[0]**k for t,v in C.items())!=0
    return a,b,e,C

def val(x):
    return mp.mpf(x.numerator)/x.denominator

def test(k,q,alpha,zeta,delta,odd=False):
    m=k+1+int(odd)
    j=2*k+int(odd)
    a,b,e,C=construct(k,q,zeta/(1+alpha),zeta)
    # The odd version uses a contrast and the difference of two translates
    # by one grid point. The difference annihilates all powers through k.
    if odd:
        T={tuple(i+1 for i in t):z for t,z in C.items()}
        D1={t:T.get(t,0)-C.get(t,0) for t in set(T)|set(C)}
        assert all(sum(z*t[0]**r for t,z in D1.items())==0 for r in range(k+1))
        assert sum(z*t[0]**(k+1) for t,z in D1.items())!=0
        C={t:val(C.get(t,F(0)))+mp.j*val(D1[t]) for t in sorted(D1)}
    else:
        C={x:val(z) for x,z in C.items()}
    scale=mp.sqrt(mp.fsum(abs(t)**2 for t in C.values()))
    C={x:z/scale for x,z in C.items()}
    d=delta**2
    D=d**val(F(e))
    lam=d**(-val(zeta/alpha))
    H=lam**(-1/(1+val(alpha)))
    v=H**val(alpha)
    L=1/lam
    n=max(1,int(mp.floor(1/(8*v)+mp.sqrt(mp.eps))))
    mmt=moments(m,n,delta,[j])
    t=[5*H/8,5*H/8+D**(1/val(alpha))/20]
    for l in range(2,q):
        t.append(t[-1]+L/8)
    dist=[[4**val(alpha)*(x**val(alpha)+y**val(alpha)-abs(x-y)**val(alpha))
           for y in t] for x in t]
    @cache
    def att(z):
        return mp.exp(-mp.fsum(x*y*dist[i][l] for i,x in enumerate(z) if x
                               for l,y in enumerate(z) if y)/2)
    @cache
    def field(diff):
        z=[delta*j0/(m-1) for j0 in diff]
        f=[visibility(w).real for w in z]
        return mp.fprod(f)*m**(-mp.mpf(q)),mp.fsum(visibility(w,j)/y
                                                  for y,w in zip(f,z))
    @cache
    def counts(x):
        return tuple(x.count(t) for t in range(1,m))
    mean=group=pilot=mp.zero
    for (x,u),(y,w) in product(C.items(),repeat=2):
        noise=mp.fprod(att(tuple(int(t0==c)-int(t1==c) for t0,t1 in zip(x,y)))
                       for c in range(m))
        F0,slope=field(tuple(t1-t0 for t0,t1 in zip(x,y)))
        M,Mp=mmt(counts(x)+counts(y))
        coeff=noise*u*mp.conj(w)*F0
        mean+=coeff*M
        group+=coeff*M*slope
        pilot+=coeff*Mp
    assert max(abs(t.imag) for t in [mean,group,pilot])<mp.sqrt(mp.eps)
    mean=mean.real
    assert mean>0
    # The effect is a bounded pilot-dependent rank-one operator divided
    # by the uniform squared norm bound (2m)^(2q), plus its complement.
    K=(2*m)**(2*q)
    jac=(group+pilot)/delta**j
    scaled=D*jac**2/(mean*(K-mean))
    show(q,a,b,str(e),delta,n,len(C),mean/D,jac,pilot/delta**j,scaled)
    mmt.cache_clear()
    return mean/D,jac,scaled

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--q',type=int,nargs='+',default=list(range(2,7)))
    ap.add_argument('--k',type=int,default=5)
    ap.add_argument('--odd',action='store_true')
    ap.add_argument('--alpha',type=F,default=F(5,3))
    ap.add_argument('--zeta',type=F,default=F(2))
    ap.add_argument('--dps',type=int,default=200)
    ap.add_argument('--deltas',nargs='+',default=['1e-4','1e-8','1e-12'])
    args=ap.parse_args()
    mp.dps=args.dps
    assert args.zeta<=args.k
    print('q a b E delta pilots support mean-over-D scaled-dtheta scaled-pilot-only scaled-binary-FI')
    for q in args.q:
        for delta in args.deltas:test(args.k,q,args.alpha,args.zeta,mp.mpf(delta),args.odd)
