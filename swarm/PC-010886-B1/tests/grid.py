"""Tests of the shifted grid, cancellation and scale sums."""
import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from itertools import product
from fractions import Fraction as Q
from math import exp,log,factorial
import numpy as np
def nested():
    # Single chain 0,..,8. Gamma_* fixes endpoints. Level 1 fixes every even site.
    # Interaction factors are 2 or 1. Spin and bond variables combined on two axes.
    n=9; maxorder=5
    spins=list(product((-1,1),repeat=n))
    ops=[i for i in range(n-1)]
    one={(0,0):Q(1)}
    def add(a,b,k=1):
        c=a.copy()
        for p,v in b.items():c[p]=c.get(p,0)+v*k
        return {p:v for p,v in c.items() if v!=0}
    def prod(a,b):
        c={}
        for (i,j),u in a.items():
            for (p,q),v in b.items():
                if i+j+p+q<=maxorder:c[i+p,j+q]=c.get((i+p,j+q),0)+u*v
        return c
    def power(x,e):
        assert (0,0) not in x
        b=one
        z={} if e=='log' else one
        for j in range(1,maxorder+1):
            b=prod(b,x)
            z=add(z,b,Q((-1)**(j-1),j) if e=='log' else Q(1,factorial(j)))
        return z
    def average(arr):
        ret={}
        for a,p in arr:ret=add(ret,a,p)
        return ret
    weights={s:2**sum(s[j]==s[j+1] for j in ops) for s in spins}
    mass=sum(weights.values())
    def gridmu(allv,g):
        S={}
        for s in spins:
            key=tuple(s[i] for i in g)
            S.setdefault(key,[]).append(s)
        out={}
        for k,Group in S.items():
            z=sum(weights[s] for s in Group)
            mu=average((allv[s],Q(weights[s],z)) for s in Group)
            for s in Group:out[s]=mu
        return out
    # All variables in the top open cell, no external grid variables.
    def raw(s,lo,hi):
        return {(0,1):Q(sum((i+1)*s[i] for i in range(lo+1,hi))), (1,0):Q(sum((2-i)*s[i]*s[i+1] for i in range(lo,hi)))}
    def mean(val):
        return average((val[s],Q(weights[s],mass)) for s in spins)
    def condlin(val,g):
        z=gridmu(val,g)
        L=gridmu({s:power(val[s],'exp') for s in spins},g)
        H={s:power(add(L[s],one,-1),'log') for s in spins}
        E={s:add(H[s],z[s],-1) for s in spins}
        return H,E
    child={}; constants={}; nonlinear={}
    for j in [2,4,8]:
        for lo in range(0,n-1,j):
            hi=lo+j; mid=(lo+hi)//2
            g=[i for i in range(n) if not lo<i<hi]
            X={s:raw(s,lo,hi) for s in spins}
            if j==2:Y=X
            else:
                Y={s:add(add(child[lo,mid][s],child[mid,hi][s]),{(0,1):Q((mid+1)*s[mid])}) for s in spins}
            H,E=condlin(Y,g)
            H0,_=condlin(X,g)
            M=mean(H)
            child[lo,hi]={s:add(H[s],M,-1) for s in spins}
            Z=mean(H0)
            assert all(add(H0[s],Z,-1)==child[lo,hi][s] for s in spins)
            constants[lo,hi]=Z
            nonlinear[lo,hi]=mean(E)
            # scalar recursion for constants, linear term of new midpoint has zero mean
            if j>2:
                assert Z==add(add(constants[lo,mid],constants[mid,hi]),mean(E))
    def mixed(a):return {p:v for p,v in a.items() if p[1]>0}
    def logmean(V):
        return power(add(mean({s:power(V[s],'exp') for s in spins}),one,-1),'log')
    lhs=mixed(logmean(X))
    rhs=mixed(logmean(child[0,8]))
    for val in nonlinear.values():rhs=add(rhs,mixed(val))
    assert lhs==rhs
    print('Exact recursion through degree',maxorder,'all cells passed')
    print('spin-containing log coefficients')
    for k in sorted(lhs):print(k,lhs[k])
def shifts():
    # Test the Jensen bound with and without requiring common cell.
    N=128; X=np.array(list(product(range(N),repeat=3)),dtype=np.int16)
    for B in (((2,8,3),(3,8,4)),((0,0,0),(1,0,0)),((0,0,0),(0,0,0))):
        A=B+((181,0,66),)
        logs=0.
        for v in A:
            V=X-v
            ell=0.
            for j in range(1,8):
                d=V%2**j
                d=np.maximum(1,np.minimum(d,2**j-d).min(axis=1))
                ell=ell+3*np.maximum(0.,np.log(2.**j/((8-j)**2*d)))
            assert ell.mean()<60
            logs=logs+ell
        b=32
        sep=[X-v for v in B]
        same=(sep[0]//b==sep[1]//b).all(axis=1)
        for d in sep:same&=(d%b!=0).all(axis=1)
        pr=same.mean()
        assert pr>=.5
        assert (np.exp(-logs)*same).mean()>=pr*exp(-60*len(A)/pr)
        print('common-cell shift',B,'probability %.8g log-cost %.8g'%(pr,float(logs.mean())))
def sums():
    # Numerical geometric recurrence using intentionally weak exponents.
    u=1.01;w=2.25;t=1.02;a=.01
    for deg,k in ((2*u,t),(u+w,0.)):
        for d in (8,16,24,64):
            j=d;nu=j//2
            def delta(i):return 2.**min(0,nu-i)
            f=sum((1+j-i)**12*2.**(-(j-i)*(deg+k-3))*delta(i)**a for i in range(j+1))
            g=delta(j)**a*sum((1+j-i)**12*2.**(-(j-i)*(deg+k-3-a)) for i in range(j+1))
            assert f<=1.000000000001*g
            print('exponent sum %.3f depth %d ratio %.10g'%(deg+k,d,f/g))
if __name__=='__main__':nested();shifts();sums()
