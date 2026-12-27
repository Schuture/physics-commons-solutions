#!/usr/bin/env python3
"""Small tests for UNIFORM. All scale comparisons are checked separately in the proof."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from numpy.linalg import norm
from itertools import combinations,product
from math import exp,log,log1p,pi,floor,ceil
from functools import lru_cache
from verify_hierarchy import unitary,eigen,configs,Id,Z
from verify_sensitivity import minsep,spectrum
from verify_mass import cluster_power
from verify_encoder import basis
seed=443952
rng=np.random.default_rng(seed)

def flags():
    worst=np.zeros(10)
    calls=0
    for n in (1,2,3):
        D=2**n
        x,y=np.triu_indices(D,1)
        for i in range(27):
            h=rng.uniform(-.9,.9,n)
            g=rng.uniform(.2,.6)
            j=rng.uniform(.1,.7,n-1)
            U=unitary(h,j,np.full(n,g))
            z,V=eigen(U)
            Q=abs(V.T)**2@configs(n)
            b=np.prod(z[:,None]-z+np.eye(D),axis=1)
            t=rng.uniform(.18,1.48)
            G=((z[x]-z[y])**2+t*t*z[x]*z[y])/(z[x]*z[y])
            worst[0]=max(worst[0],np.max(abs(G-t*t+abs(z[x]-z[y])**2)))
            # Directional derivative via sum of determinants with one replaced column
            X=configs(n)[:,0]
            a=[]
            for u in z:
                M=np.eye(D)*u-U
                def rep(k):
                    N=M.copy()
                    N[:,k]=1j*U[:,k]*X[k]
                    return np.linalg.det(N)
                a.append(sum(rep(k) for k in range(D)))
            a=np.array(a)
            f=b*z
            H=((a[x]*f[y]-a[y]*f[x])**2+t*t*(f[x]*f[y])**2)/(f[x]*f[y])**2
            worst[1]=max(worst[1],np.max(abs(H+(Q[x,0]-Q[y,0])**2-t*t)))
            diff=abs(Q[x]-Q[y]).max(axis=1)
            tau=exp(-exp(rng.uniform(-3.5,.91)))
            jmax=cluster_power(Q,tau)
            F=log(-log(tau))
            v=min(diff)
            A=max(0.,log(-log(min(v,tau)))-F)
            cost=A+7*log(jmax)
            for s in range(1,17):
                pred=(s<=7*log(jmax) or v<=exp(-exp(F+s-7*log(jmax))))
                assert pred==(cost>=s)
                calls+=1
            gap=minsep(z)
            h1=1.e-8*gap**2
            z1,W=spectrum(unitary(h+h1*X[0]*np.eye(n)[0],j,np.full(n,g)),z)
            Q1=abs(W.T)**2@configs(n)
            worst[2]=max(worst[2],max(abs(z1-z))/h1)
            worst[3]=max(worst[3],np.max(abs(Q-Q1))*gap/(4*h1))
            # Jitter inverse derivative on thresholds in [exp(-exp(U)),1].
            u=rng.uniform(-2,1.1)
            e0=1.e-6
            v0=rng.uniform(.13,.87)
            y0=exp(-exp(u+v0))
            width=log(-log(y0-e0))-log(-log(y0+e0))
            worst[4]=max(worst[4],width*exp(u)*exp(-exp(u+1))/(2*e0))
    for delta in (.16,.37,.68,.92):
        for zeta in (1.e-6,.012,.77,1.4,2.,3.,5.):
            t=lambda d:zeta**(1/d)
            y=lambda d:np.expm1(t(d))
            def u(d):
                q=t(d)
                # On the chosen circle |Im q|<pi/4. If Re q exceeds 8 the
                # amplitude is below the smallest positive double.
                v=np.where(np.real(q)>8,8,q)
                return np.exp(-np.expm1(v))
            r=1.e-2*delta**2/((1+t(delta))*(1+abs(log(zeta))))
            c=delta+r*np.exp(2j*pi*np.arange(100)/100)
            worst[5]=max(worst[5],max(abs(t(c).imag))/(pi/4))
            worst[6]=max(worst[6],max(abs(u(c)))/np.e)
            lo=max(.1,delta-.04)
            hi=min(.99,delta+.04)
            for d in np.linspace(lo,hi,7):
                dm=hi if zeta>=1 else lo
                worst[7]=max(worst[7],t(dm)/t(d))
                if t(d)<5:
                    ym=y(dm)
                    deriv=abs(t(d)*log(zeta)/d**2*exp(t(d))*u(d))
                    worst[8]=max(worst[8],deriv*exp(ym/2)/200)
            # Cauchy coefficient approximation by DFT on the small parameter circle
            co=np.fft.fft(u(c))/len(c)
            D=delta+.33*r
            est=sum(co[j]*.33**j for j in range(19))
            worst[9]=max(worst[9],abs(est-u(D))/((1/3)**19*1.6*np.e))
    print("flag calls",calls,"gap and velocity cleared errors, displacement,"
          " jitter, complex tube, common height, derivative and approximation ratios",worst)
    assert max(worst)<1.0001 and max(worst[:2])<1.e-9

def truth():
    # Toy version with a low bottom scale; compare explicit disjunction
    # over disjoint collections with the interval recursion by right endpoint.
    N=11
    H=3
    intervals=[(x,y) for x in range(N) for y in range(x+1,min(N,x+H)+1)]
    knots={p:sorted(rng.uniform(-1.,1.,size=4)) for p in intervals}
    levels={p:rng.integers(0,9,size=5) for p in intervals}
    whole=sorted(sum(knots.values(),[]))
    supports=[]
    checks=0
    for t in [(a+b)/2 for a,b in zip([-1.]+whole,whole+[1.])]:
        scores={p:levels[p][np.searchsorted(knots[p],t)] for p in intervals}
        @lru_cache(None)
        def test(l,r):
            nonlocal checks
            n=r-l
            if n<=H: return scores[l,r]
            lo=max(2,n//3)
            hi=n//2
            cand=[(x,y) for x in range(l,r) for y in range(x+lo,min(r,x+hi)+1)]
            @lru_cache(None)
            def best(x):
                if x==l: return 0
                return max([best(x-1)]+[best(i)+test(i,j) for i,j in cand if j==x])
            def enum(a):
                return max([0]+[test(i,j)+enum(j) for i,j in cand if i>=a])
            z=best(r)
            assert z==enum(l)
            checks+=1
            return min(floor(z*1.05),20) if z>=log(n+2)*3 else 0
        supports.append(test(0,N))
    print("truth intervals",len(supports),"disjoint-list checks",checks,
          "distinct root scores",sorted(set(supports)))
    assert checks>200
def budgets():
    worst=np.zeros(6)
    for delta in (.12,.45,.72,.95,.995):
        k=1+(min(1/delta,2)-1)*.6
        e=(k-1)/(20*k)
        theta=1-5*e
        a0,a,ap=1-4*e,1-3*e,1-2*e
        b=(1+ap**k)/2
        bp=(1+b)/2
        B0=e
        chi=k*theta-B0
        ell=(chi+1/a0)/2
        C=max(12.,80/(e*e))
        Gamma=ap**(-B0)*((1-1/(C*log(2)))/(1+6/C))**theta
        assert 1/k<theta<a0<a<ap<1 and Gamma>1
        worst[0:4]=np.maximum(worst[0:4],[1/(ell*a0),ell/chi,1/Gamma,ap**k/b])
        for rep in range(150):
            # Conditional implication between rounded costs.
            KK=np.log(rng.integers(1,36,15))
            AA=rng.uniform(0.,1.e6,15)
            Ti=AA+C*KK
            K0=KK.sum()
            r0=rng.uniform(1.,1.e4)
            T=max(0.,max(AA)+6*K0-r0)+C*K0
            s=np.floor(T)
            minsum=(1-1/(C*log(2)))*max(r0,s/(1+6/C))
            worst[4]=max(worst[4],minsum/np.floor(Ti).sum())
            # Cost aggregation in (A46).
            worst[5]=max(worst[5],Gamma*max(r0,s)**theta/
                    (ap**(-B0)*sum(np.floor(Ti)**theta)))
    print("two resolution separations, probability slack, interpolation"
          " and rounded aggregation ratios",worst)
    assert max(worst)<1.

def variation():
    worst=np.zeros(6)
    def calc(U,O,k):
        z,V=eigen(U)
        M=V.conj().T@O@V
        R=1-z.conj()[:,None]*z
        I=~np.eye(len(z),dtype=bool)
        if k==0: M[I]=0
        else:
            M[I]/=R[I]**k
            M[~I]=0
        return V@M@V.conj().T
    for n in (2,3):
        d=2**n
        O=np.kron(Z,np.eye(d//2))
        for trial in range(14):
            h=rng.uniform(-1.5,1.5,n)
            j=rng.uniform(.12,.45,n-1)
            j[0]=0.
            g=.47
            U=lambda x,v:unitary(h+v*np.eye(n)[0],j+x*np.eye(n-1)[0],np.full(n,g+v))
            sep=minsep(eigen(U(0,0))[0])
            x=sep*1.e-5
            r=sep/(128*n)
            for k in (0,1,2):
                M=calc(U(0,0),O,k)
                old=unitary(h[:1],np.array([]),[g])
                worst[k]=max(worst[k],norm(M-np.kron(calc(old,Z,k),np.eye(d//2)),2)*sep**k/(d*d))
                diff=norm(M-calc(U(x,0),O,k),2)
                worst[3]=max(worst[3],diff*sep**(k+1)/(16*d*d*x))
                p=calc(U(x,r),O,k)-calc(U(0,r),O,k)
                q=calc(U(x,-r),O,k)-calc(U(0,-r),O,k)
                worst[4]=max(worst[4],norm(p-q,2)*sep**(k+2)/(2*r*128*n*d*d*x))
                z=calc(U(x,0),O,k)-calc(U(0,0),O,k)
                worst[5]=max(worst[5],norm(p+q-2*z,2)*sep**(k+3)/(r*r*1.e4*n*n*d*d*x))
    print("pinching and two inverse product errors, value and two derivative ratios",worst)
    assert max(worst)<1.0001 and max(worst[:3])<1.e-8
if __name__=="__main__":
    print("seed",seed)
    flags()
    truth()
    budgets()
    variation()
