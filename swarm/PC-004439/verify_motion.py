#!/usr/bin/env python3
"""Tests of simple ordered ratios, covariance, dephasing and rigidity.
Uses moderate synthetic cutoffs. Time in the dynamics is an integer.
"""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from numpy.linalg import norm,det
from scipy.linalg import expm
from math import log,exp,pi
from itertools import product
from verify_hierarchy import configs,unitary,eigen,tensor,kick,gap
from verify_sensitivity import spectrum,minsep
from verify_encoder import project,basis
seed=443946
rng=np.random.default_rng(seed)

def ratios(z):
    a=z[:,None]*np.conj(z[None,:])
    return np.r_[1.,a[~np.eye(len(z),dtype=bool)]]

def boundary(v):
    s=configs(int(round(np.log2(len(v)))))
    Z=v.conj().T@(s[:,0,None]*v)
    W=v.conj().T@(s[:,-1,None]*v)
    return Z,W

def connected(v):
    Z,W=boundary(v)
    return ((Z@W).diagonal()-Z.diagonal()*W.diagonal()).real

def simple():
    worst=np.zeros(10)
    for n in (1,2,3):
        rmins=[]
        for it in range(25):
            g=rng.uniform(.14,.59)
            h=rng.uniform(-2.,2.,n)
            j=rng.uniform(.12,.56,n-1)
            A=unitary(h,j,np.full(n,g))
            z,Q=eigen(A)
            d=2**n
            a=rng.uniform(.32,.47)
            B=kick(g)*np.exp(-1j*np.array([a,-a]))
            omg=np.arccos(np.cos(g)*np.cos(a))
            da=np.cos(g)*np.sin(a)/np.sin(omg)
            d2=np.cos(g)*np.cos(a)*np.sin(g)**2/np.sin(omg)**3
            v,W=spectrum(B,np.exp(-1j*omg*np.array([1.,-1.])))
            G=np.kron(Q,W)
            lab=np.kron(z,v)
            P,R=boundary(Q)
            _,S=boundary(W)
            vel=R.diagonal().real
            worst[0]=max(worst[0],norm(S.diagonal()-[da,-da]))
            vr=np.kron(vel,np.array([da,-da]))
            bd=np.kron(vel,np.array([d2,-d2]))
            def restored(t):
                return unitary(np.r_[h,a],np.r_[j,t],np.full(n+1,g))
            U=restored(0.)
            sep=minsep(lab)
            worst[1]=max(worst[1],norm(U-np.kron(A,B)))
            delta=sep*3.e-5
            pp,L=spectrum(restored(delta),lab)
            pm,M=spectrum(restored(-delta),lab)
            pder=-np.angle(pp*np.conj(pm))/(2*delta)
            tder=(_bd(L)-_bd(M))/(2*delta)
            worst[2]=max(worst[2],max(abs(pder-vr)))
            worst[3]=max(worst[3],max(abs(tder-bd)))
            # endpoint connected correlator derivative
            cov=np.zeros(len(lab))
            for p in range(d):
                for w in range(2):
                    i=2*p+w
                    for q in range(d):
                        if q==p: continue
                        y=lab[2*q+1-w]
                        cov[i]+=2*np.real((-1j*y/(lab[i]-y))*P[p,q]*R[q,p])*abs(S[w,1-w])**2
            cd=(connected(L)-connected(M))/(2*delta)
            worst[4]=max(worst[4],max(abs(cd-cov))/(1+max(abs(cov))))
            worst[5]=max(worst[5],norm(connected(Q)-np.real(
                 (P*R.T*(1.-np.eye(d))).sum(axis=1))))
            # collisions at zero have different first velocity corrections
            zz=ratios(lab)
            dv=np.r_[0.,(vr[:,None]-vr)[~np.eye(2*d,dtype=bool)]]
            p0,p1=np.triu_indices(len(zz),1)
            cop=abs(zz[p0]-zz[p1])<1.e-11
            mind=minsep(vel)
            if np.any(cop):
                split=abs(dv[p0[cop]]-dv[p1[cop]])
                worst[6]=max(worst[6],2*da*mind/min(split))
            rmins.append(minsep(ratios(pp)))
            # first- and second-order Taylor controls at the product point
            worst[7]=max(worst[7],max(abs(-np.angle(pp*lab.conj())-delta*vr))*sep**2/(100*delta**2))
            worst[8]=max(worst[8],max(abs(_bd(L)-_bd(G)-delta*bd))*sep**2/(1000*delta**2))
            worst[9]=max(worst[9],abs(abs(S[0,1])**2-(1-da**2)))
        print("old spins",n,"least and greatest achieved transition gap",min(rmins),max(rmins))
    print("one-site, product, phase, boundary and covariance derivatives,"
          " variance, collision splitting, two Taylor ratios and transition error",worst)
    assert max(worst)<1.0001 and max(worst[:6])<2.e-5 and worst[9]<1.e-10

def _bd(V):
    return boundary(V)[1].diagonal().real

def transitions():
    worst=np.zeros(5)
    for n in (1,2,3):
        h=rng.uniform(-2.,2.,n)
        j=rng.uniform(.1,.7,n-1)
        U=unitary(h,j,np.full(n,.35))
        z,V=eigen(U)
        r=ratios(z)
        assert minsep(r)>1.e-14
        t=rng.uniform(.11,.6)+.5j
        worst[0]=max(worst[0],abs(det(np.eye(len(z)**2)*t-np.kron(U,U.conj()))-
                            np.prod(t-r)*(t-1)**(len(z)-1)))
        # suffix from a larger product with a weak crossing
        A=unitary(np.r_[h,.91],np.r_[j,0.],np.full(n+1,.35))
        B=unitary(np.r_[h,.91],np.r_[j,1.e-8],np.full(n+1,.35))
        old=np.kron(z,eigen(kick(.35)@np.diag(np.exp(-1j*np.array([.91,-.91]))))[0])
        new,evec=spectrum(B,old)
        worst[1]=max(worst[1],max(abs(new-old))/1.e-8)
        worst[2]=max(worst[2],max(abs(ratios(new)-ratios(old)))/(2.e-8))
        c=np.arange(len(z))^1
        reps=z*np.conj(z[c])
        for j in range(2):
            f=new[j::2]*np.conj(new[j::2][c])
            worst[3]=max(worst[3],max(abs(reps-f))/(2.e-8))
            worst[4]=max(worst[4],(minsep(reps)-minsep(f))/(4.e-8))
    print("ratio polynomial identity, matching and transition ratios",worst)
    assert worst[0]<1.e-8 and max(worst)<1.0001

def averages():
    worst=np.zeros(8)
    for q in (2,3,6,11):
        z=np.exp(2j*pi*(np.arange(q)+rng.uniform(-.2,.2,q))/q)
        N=503
        v=(rng.normal(size=4*q)+1j*rng.normal(size=4*q))
        u=abs(v)/sum(abs(v))
        v=v/sum(abs(v))
        z1=np.repeat(z,4)*np.exp(1j*rng.uniform(-.15,.15,4*q)/N)
        S=z1[None,:]**np.arange(N)[:,None]
        G=S.T@S.conj()/N
        partial=max(u.reshape(-1,4).sum(axis=1))
        worst[0]=max(worst[0],np.mean(abs(S@v)**2)/(partial+4/(N*minsep(z))))
        c=S@u
        f=np.r_[1.,2*(1-np.arange(1,N)/N)]
        worst[1]=max(worst[1],abs(abs(c)**2@f/N-np.sum((u[:,None]*u)*abs(G)**2)))
        worst[2]=max(worst[2],(.25/q)/(np.mean(abs(c)**2)))
        worst[3]=max(worst[3],abs(np.mean(abs(S@v)**2)-np.sum(v[:,None]*v.conj()*G)))
    # finite pigeonhole recurrence
    for d,m in ((2,15),(3,12),(4,6)):
        z=rng.uniform(0.,1.,d)
        seen={}
        hit=0
        for i in range(m**d+1):
            item=tuple((m*((z*i)%1)).astype(int))
            if item in seen:
                hit=i-seen[item]
                break
            seen[item]=i
        assert hit>0
        worst[4]=max(worst[4],hit/m**d)
        worst[5]=max(worst[5],max(abs(np.exp(2j*pi*z*hit)-1))*m/(2*pi))
        worst[6]=max(worst[6],max(abs(np.exp(2j*pi*z*hit*3)-1))*m/(6*pi))
        V=basis(d)
        P=V@np.diag(np.exp(2j*pi*z*hit))@V.conj().T
        O=basis(d)
        worst[7]=max(worst[7],norm(P.conj().T@O@P-O,2)*m/(4*pi))
    print("geometric, Fejer identity and lower ratio, sum error,"
          " pigeonhole, phase, multiple and conjugation ratios",worst)
    assert max(worst)<1.0001 and max(worst[[1,3]])<1.e-10

def budgets():
    worst=np.zeros(6)
    for al in (.04,.2,.65,.88,.99):
        a=al+(1-al)/5
        b=al+3*(1-al)/5
        worst[:2]=np.maximum(worst[:2],[a/b,(a+b)/(1+al)])
        # internal heights, test exponent and recurrence losses in iterated logs
        for x in (1000.,2000.,4000.):
            worst[2:]=np.maximum(worst[2:],[exp((a-b)*x)*log(2.),exp(-b*x),
                                           exp((a-1)*x)*log(2.),2*x*exp(-x)])
    print("scale choices and log cost ratios",worst)
    assert max(worst)<1

if __name__=="__main__":
    print("seed",seed)
    simple()
    transitions()
    averages()
    budgets()
