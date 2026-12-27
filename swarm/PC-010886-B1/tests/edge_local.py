"""Finite tests for localization at the Lee-Yang edge.
All inequalities are tested over the rationals. The root comparison uses floating point.
"""
from itertools import product
from fractions import Fraction as Q
from math import factorial,prod,pi
from functools import cache
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import numpy as np
def run(n,edges):
    sites=range(n)
    w0=[(s,prod(z if s[i]==s[j] else Q(1) for i,j,z in edges)) for s in product((-1,1),repeat=n)]
    total=sum(w for _,w in w0)
    states=[(s,w/total) for s,w in w0]
    J=8
    def moment(f):
        return sum((w*f(s) for s,w in states),Q(0))
    def derivative_jet(key):
        # exact 2j Taylor coefficient of -log E exp(i t sum [1+d_i]sigma_i)
        # evaluated with uniform base and coefficients of at most two perturbations.
        a,b=key
        from collections import defaultdict
        A=[defaultdict(Q) for i in range(J+1)]
        H=[defaultdict(Q) for i in range(J+1)]
        for k in range(J+1):
            for j in range(2):
                for l in range(2):
                    if j+l<=2*k:
                        A[k][j,l]=(-1)**k*moment(lambda s:sum(s)**(2*k-j-l)*s[a]**j*s[b]**l)/factorial(2*k-j-l)
            for j in range(2):
                for l in range(2):
                    if k:
                        H[k][j,l]=-A[k][j,l]-sum((i*H[i][u,v]*A[k-i][j-u,l-v] for i in range(1,k) for u in range(j+1) for v in range(l+1)),Q(0))/k
                    assert H[k][j,l]>=0
        return H
    @cache
    def coeff(B):
        A=[(-1)**m*moment(lambda s:sum(s[i] for i in B)**(2*m))/factorial(2*m) for m in range(J+1)]
        L=[Q(0)]
        for k in range(1,J+1):
            L.append(-A[k]-sum((i*L[i]*A[k-i] for i in range(1,k)),Q(0))/k)
            assert L[-1]>0
            if k%2==0:
                assert L[k]<=Q(k,4)*L[k//2]**2
        return L
    def pair(a,b,cosx):
        # all moments at a purely imaginary uniform field. Keep the sin factor out
        c=[Q(1),cosx]
        s=[Q(0),Q(1)]
        for r in range(n):
            c.append(2*cosx*c[-1]-c[-2])
            s.append(2*cosx*s[-1]-s[-2])
        c=c[:n+1]+c[n:0:-1];s=s[:n+1]+[-x for x in s[n:0:-1]]
        Z=moment(lambda v:c[sum(v)])
        assert Z>0
        mag=lambda i: moment(lambda v:s[sum(v)]*v[i])/Z
        return moment(lambda v:c[sum(v)]*v[a]*v[b])/Z+(1-cosx**2)*mag(a)*mag(b)
    x=Q(399,401)
    d={(a,b):derivative_jet((a,b)) for a in sites for b in sites}
    for a,b in d:
        g=pair(a,b,Q(1));r=pair(a,b,x);t=pair(a,b,2*x*x-1)
        assert 0<=g<=r<=t and r*r<=g*t
        assert g==d[a,b][1][1,1]
        z2=2*(1-x)
        for j in range(1,J+1):
            assert d[a,b][j][1,1]*z2**(j-1)<=r
    for j in range(1,J+1):
        assert sum(A[j][1,1] for A in d.values())==2*j*(2*j-1)*coeff(tuple(sites))[j]
    def check_roots(B):
        # zeros with 2pi periodicity in the fugacity, lift close ones
        poly=[0.]*(len(B)+1)
        for v,w in states:poly[sum(v[i]==-1 for i in B)]+=float(w)
        zeros=np.roots(poly)
        assert max(abs(abs(zeros)-1))<1.e-5
        ref=coeff(B)
        for k in range(2,J+1):
            y=np.angle(zeros)[:,None]/2+pi*np.arange(-600,601)
            calc=(abs(y)**(-2*k)).sum()/(2*k)
            assert abs(calc/float(ref[k])-1)<1.e-7
    for h in range(1,n+1):
        B=tuple(range(h))
        C=tuple(sites)
        check_roots(B)
        for j in range(1,J+1):
            # All ordered tuples starting at a in B and missing the localization
            # are charged to an ordered pair a,b with b outside.
            for k in range(1,h+1):
                lhs=sum(d[a,a][j][1,0] for a in range(k))
                err=sum(d[a,b][j][1,1] for a in range(k) for b in range(h,n))
                assert lhs<=2*j*coeff(B)[j]+err
    print(n,'sites, log convex comparison, Hessian localization and doubling through',2*J,'passed')
    print('floating root reconstruction on',n,'supports passed')

if __name__=='__main__':
    for n in (4,6,7):
        run(n,[(i,j,Q(12+i,10)) for i,j in product(range(n),repeat=2) if i<j and j-i<=2])
