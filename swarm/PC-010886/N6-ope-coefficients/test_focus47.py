"""Exact check of degree reduction after forming full mixed jets at high order.

The production order is to shift the radial data, shorten and transform.
Here the comparison side shifts the complete transformed Taylor arrays.
"""
from radial import require,levels,indices
from positive import lows,highs,UNIT
from separable import series
from compact import packed
from focus import CENTER,RADIUS,ORDER,centered,radii
from math import comb
import sys,time

def compare(L,ell,K,n):
    t=time.monotonic()
    a,b=CENTER.numerator,CENTER.denominator
    r=RADIUS.denominator
    C,fac,T=levels(ell,K,True)
    A,B,p,s=centered(T,K,n)
    require(p==r**K and s==b**K,'external scale')
    err=radii(L,ell,K,B)
    scale,f,short=series(L,ell,K,True,C*s,fac,A,n+1)
    S,g,full=series(L,ell,K,True,C,fac,T,K+1)
    require(C>0 and scale==S*b**K and f==g==fac,'radial scale')
    P=L+len(fac)+1
    require(len(err)==P and len(short)==len(full)==2,'size')
    print('Ready',L,ell,K,len(fac),'seconds',round(time.monotonic()-t,2),flush=True)
    # Coefficient of v^j after multiplying (a/b+v)^m by b^K.
    shift=[[0 if m<j else comb(m,j)*a**(m-j)*b**(K-m+j) for m in range(K+1)] for j in range(K+1)]
    def transform(col):
        require(len(col)==P*(K+1),'jet shape')
        parts=[col[i:i+P] for i in range(0,len(col),P)]
        return packed(shift,parts)
    count=checks=0
    for (U,V),(X,Y) in zip(short,full):
        require(len(U)==len(V)==len(X)==len(Y)==len(indices(L)),'basis')
        for h,(u,v,x,y) in enumerate(zip(U,V,X,Y)):
            if h%200==0:print('basis',h,'seconds',round(time.monotonic()-t,2),flush=True)
            A=transform(x)
            B=transform(y)
            require(len(u)==len(v)==P*(n+1),'low degree shape')
            for j in range(n+1):
                require(u[j*P:(j+1)*P]==A[j] and v[j*P:(j+1)*P]==B[j],'low transform')
                count+=2*P
            bounds=[0]*P
            for j in range(n+1,K+1):
                for i,(c,d) in enumerate(zip(A[j],B[j])):
                    w=max(abs(lows(c,d)),abs(highs(c,d)))
                    bounds[i]=bounds[i]*r+w
            require(all(v*64**K<=w*UNIT for v,w in zip(bounds,err)),'Taylor error')
            checks+=P
    print('PASS',L,ell,K,n,count,'exact entries',checks,'absolute tails',round(time.monotonic()-t,2),flush=True)

if __name__=='__main__':
    compare(7,2,8,4)
    for arg in sys.argv[1:]:
        l,K=map(int,arg.split(','))
        compare(47,l,K,ORDER)
