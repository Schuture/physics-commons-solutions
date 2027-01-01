"""Finite constant-comparison Airy matrix. No integrals or image discretization.

Jacobi and Lommel coefficients are formed exactly. The final least-squares
minimum is computed in double precision for scaling tables, or entirely
in fractions with --exact M H DENOMINATOR.
"""
from fractions import Fraction as Q
from functools import lru_cache
from math import comb, sqrt
import argparse
import numpy as np
from rings import T, dot, last_pivot


@lru_cache(None)
def generalized(x,k):
    p=Q(1)
    for i in range(k):
        p=p*(x-i)/(i+1)
    return p


def jacobi(n,h):
    return [(-1)**(n-v)*comb(n+h,n-v)*generalized(n+h+v+Q(3,2),v)
            for v in range(n+1)]


def projection(n,h):
    # Project (1-x²-y²)^(3/2) (x+i y)^h sum_v a_v (x²+y²)^v onto x.
    # Divide by integral (1-t²)^(3/2) dt and take two derivatives.
    j=h+2*n
    p=[Q(0)]*(j+5)
    moments=[Q(1)]
    for v in range(j//2):
        moments.append(moments[-1]*Q(2*v+1,2*v+6))
    for i,alpha in enumerate(jacobi(n,h)):
        for v in range(h//2+1):
            for b in range(i+1):
                c=alpha*(-1)**v*comb(h,2*v)*comb(i,b)*moments[b+v]
                for k in range(v+b+3):
                    p[h+2*i-2*v-2*b+2*k]+=c*(-1)**k*comb(v+b+2,k)
    p=[p[k]*k*(k-1) for k in range(2,len(p))]
    # Legendre polynomial by Rodrigues.
    expected=[Q(0)]*(j+3)
    for k in range(j+3):
        v=2*k-j-2
        if v>=0:
            expected[v]=8*generalized(n+Q(3,2),n)*Q(
                (-1)**(j+2-k)*comb(j+2,k)*comb(2*k,j+2),2**(j+2))
    assert p==expected


def columns(m,h):
    assert (m-h)%2==0 and 0<=h<=m and m>=1
    q=(m-h)//2
    ns=list(range(int(h==0),q+1))
    ring=[]
    weights=[]
    offsets=[]
    for n in ns:
        a=jacobi(n,h)
        offsets.append(-a[0] if h==0 else Q(0))
        x=[Q(0)]*max(m-1,0)
        for i,c in enumerate(a):
            if c:
                for t,d in enumerate(T(2*i+h,h)):
                    x[t]+=c*d
        ring.append(x)
        weights.append(generalized(n+Q(3,2),n)**2/Q(4*n+2*h+5,2))
    scale2=(m+1)*(comb(m,q)/a[-1])**2
    return ring,weights,offsets,scale2


def exact(m,h,d):
    ring,w,offset,scale=columns(m,h)
    rows=[[Q(int(i==j))*w[i]+Q(2,5)*offset[i]*offset[j]+d*dot(x,y)
           for i,x in enumerate(ring)] for j,y in enumerate(ring)]
    return scale*last_pivot(rows)


def floating(m,h,denominators):
    ring,w,offset,scale=columns(m,h)
    b=np.vstack([np.diag(np.sqrt(np.array(w,float))),
                         sqrt(.4)*np.array(offset,float)])
    a=np.array(ring,float).T/np.sqrt(np.arange(2,m+1))[:,None]
    values=[]
    for d in denominators:
        X=np.vstack([b,sqrt(d)*a])
        U=np.linalg.qr(X,mode="r")
        values.append(float(scale)*U[-1,-1]**2)
    return values


def run(degrees):
    count=0
    for j in range(17):
        for h in range(j%2,j+1,2):
            projection((j-h)//2,h)
            count+=1
    for m in (7,8,15,16):
        for h in range(m%2,m+1,2):
            for d,value in zip([4,4096],floating(m,h,[4,4096])):
                assert abs(value/float(exact(m,h,d))-1)<1e-10
    print(f"{count} exact Radon projections, 52 QR checks against fractions")
    print("         bulk+ring minimum/(m^3/Delta^(2/3))")
    print("  m   h       1/4        1/m        1/m^2      1/m^3       1/m^4")
    for m in degrees:
        den=[4,m,m*m,m**3,m**4]
        for h in [m%2,2*int(m**.5/2)+m%2]:
            v=floating(m,h,den)
            print(f"{m:3} {h:3}", " ".join(f"{z/m**3/d**(2/3):10.6g}" for z,d in zip(v,den)),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--exact",nargs=3,type=int,metavar=("M","H","RECIPROCAL_WIDTH"))
    parser.add_argument("--degrees",nargs="+",type=int,default=[20,40,80,120])
    a=parser.parse_args()
    if a.exact:
        print(exact(*a.exact))
    else:
        run(a.degrees)
