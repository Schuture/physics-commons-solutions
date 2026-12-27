#!/usr/bin/env python3
"""Local loop identities and the whole-child comparison in LOOPS.md."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
from math import pi,exp,log
import numpy as np
from numpy.linalg import norm,det
from scipy.linalg import expm,schur
import itertools
from verify_hierarchy import configs,kick,tensor,gap
from verify_tangents import word,strings,local,Z
from verify_pulses import rand_her

seed=443926
rng=np.random.default_rng(seed)

def generators(n,eps):
    paulis=strings(n)
    gates,special=word(n)
    start=0
    raw=[]
    records=[]
    for j,index in enumerate(special):
        path=gates[start:index]
        l=len(path)
        assert l<=2*n
        start=index+1+l
        signed=[]
        for signs in itertools.product((-1.,1.),repeat=l):
            mat=np.eye(2**n)
            for q,h in zip(path,signs):
                mat=np.cos(eps)*mat-1j*h*np.sin(eps)*(q@mat)
            A=mat.conj().T@gates[index]@mat
            signed.append((len(raw),np.prod(signs)/(2*np.sin(2*eps))**l))
            raw.append(A)
        ref=sum(s*raw[i] for i,s in signed)
        eta=np.sign(np.trace(ref@paulis[j+1]).real)
        records.append(([(i,s*eta) for i,s in signed],paulis[j+1]))
    return raw,records
def signed():
    worst=np.zeros(6)
    for n in (1,2,3):
        eps=.058
        raw,rec=generators(n,eps)
        d=2**n
        assert len(raw)<=16**n
        noise=1.e-8
        a=rng.uniform(-noise,noise,len(raw))
        U=np.eye(d,dtype=complex)
        Bs=np.zeros((len(raw),d,d),complex)
        for i in range(len(raw)-1,-1,-1):
            Bs[i]=U@raw[i]@U.conj().T
            U=U@(np.cos(a[i])*np.eye(d)-1j*np.sin(a[i])*raw[i])
        deformed=[np.eye(d)]
        base=[np.eye(d)]
        for coef,Q in rec:
            approx=sum(z*raw[i] for i,z in coef)
            R=sum(z*Bs[i] for i,z in coef)
            cost=sum(abs(z) for i,z in coef)
            worst[0]=max(worst[0],norm(approx-Q,2))
            worst[1]=max(worst[1],cost*eps**(2*n))
            worst[2]=max(worst[2],norm(approx-R,2)/(2*cost*len(raw)*noise))
            deformed.append(R)
            base.append(Q)
        O=rand_her(d)
        x=np.linalg.solve(np.array(deformed).reshape(d*d,-1).T,O.ravel())
        y=sum(xi*w for xi,w in zip(x,deformed))
        worst[3]=max(worst[3],norm(y-O,2))
        worst[4]=max(worst[4],sum(abs(x))/(2*4**n))
        i=int(rng.integers(len(raw)))
        v=.5
        V=np.eye(d,dtype=complex)
        for j,(t,q) in enumerate(zip(a,raw)):
            u=t+v*(j==i)
            V=np.cos(u)*V-1j*np.sin(u)*q@V
        worst[5]=max(worst[5],norm(V-expm(-1j*v*Bs[i])@U,2))
        print("size",n,"slots",len(raw),"supersets",16**n)
    print("signed formula, cost and perturbation ratios, expansion error, inverse"
          " coefficient ratio, left angle identity error",worst)
    assert max(worst[[0,3,5]])<1.e-8 and max(worst)<1.
def cut():
    worst=np.zeros(7)
    for n in (1,2,3):
        d=2**n
        for _ in range(8):
            A,B=expm(-1j*rand_her(d)),expm(-1j*rand_her(2))
            X,V=schur(A,output='complex')
            Y,W=schur(B,output='complex')
            U0=np.kron(A,B)
            W0=np.kron(V,W)
            z0=np.diag(X)[:,None]*np.diag(Y)
            y=gap(z0.ravel())*.001
            R=rand_her(2*d)
            F=expm(-1j*y*R)
            U=F@U0
            T,Q=schur(U,output='complex')
            def mean(A):
                return Q@np.diag((Q.conj().T@A@Q).diagonal())@Q.conj().T
            L=[np.kron(np.outer(v,np.conj(v)),np.eye(2)) for v in V.T]
            R0=[np.kron(np.eye(d),np.outer(v,np.conj(v))) for v in W.T]
            bound=max(norm(P-mean(P),2) for P in L+R0)
            lose=max(norm(P@Z-mean(P@Z),2) for P in L for Z in R0)
            overlap=abs(W0.conj().T@Q)**2
            match=np.argmax(overlap,axis=1)
            assert len(set(match))==2*d
            q=Q[:,match]
            phase=np.diag(W0.conj().T@q)
            q=q*(phase.conj()/abs(phase))
            worst[0]=max(worst[0],lose/(4*bound))
            worst[1]=max(worst[1],max(1-overlap.max(axis=1))/(4*bound))
            worst[2]=max(worst[2],norm(q-W0,2)/np.sqrt(8*bound*2*d))
            H=rand_her(2*d)
            H1=F@H@F.conj().T
            worst[3]=max(worst[3],norm(H-H1,2)/(2*y))
            for l in (5,25):
                up=np.linalg.matrix_power(U,l)
                u0=np.linalg.matrix_power(U0,l)
                worst[4]=max(worst[4],norm(up.conj().T@H@up-u0.conj().T@H@u0,2)/(2*l*y))
                rev=sum(np.linalg.matrix_power(U,m)@H1@np.linalg.matrix_power(U,-m)
                        for m in range(l))/l
                frw=sum(np.linalg.matrix_power(U,-m)@H1@np.linalg.matrix_power(U,m)
                        for m in range(l))/l
                worst[5]=max(worst[5],abs(norm(rev-mean(H1),2)-norm(frw-mean(H1),2)))
                S=expm(-.1j*H)
                worst[6]=max(worst[6],norm(F@S@U0-expm(-.1j*H1)@U,2))
    print("product projectors, column weight, alignment, generator and short"
          " time ratios, reversed mean and insertion errors",worst)
    assert max(worst)<1.00001 and max(worst[5:])<1.e-10
def scales():
    full=sum(m*(4*m+1)*16**m*exp(-8*m) for m in range(1,50))
    assert full<1.
    print("partial time-budget upper sum",full)
    worst=np.zeros(4)
    for m in range(1,251):
        logeps=-16.*m  # zeta=1 maximizes these remainders
        remainder=log(2)+m*log(64)+14*m*logeps
        assert remainder<log(.5)
        worst[0]=max(worst[0],exp(remainder))
    for alpha in (.12,.22,.35,.43,.485):
        p=(2+1./alpha)/2.
        rho=(1./alpha+(p+2)/(1+2*alpha))/2.
        k=(1+2*alpha)*rho-2-p
        assert 2<p<rho<1./alpha and k>0.
        for r in (16.,32.,512.):
            y=(r/2)**rho
            d0=r**p
            # only check after d0/y is suitably small
            if d0>=y/2: continue
            t=y*np.array([1.,2.,4.,16.])
            prob=(t-d0)**(-alpha)-(t+d0)**(-alpha)
            ub=2*d0*alpha*(t-d0)**(-alpha-1)
            worst[1]=max(worst[1],max(prob/ub))
        # large scales on logs: include all exponential storage factors
        logr=max(10.,log(1.e5)/(p-2))
        ea=320*exp(-(p-2)*logr)
        ra=exp(-(p-1)*logr)
        worst[2]=max(worst[2],(2*ra*log(2)+ea+2/3)/(1-1/4))
        worst[3]=max(worst[3],(ea+1/8)*6)
        assert ea<1/24
    print("Neumann bound, Pareto separation, Markov and spanning ratios",worst)
    assert max(worst)<1.
if __name__=="__main__":
    print("seed",seed)
    signed()
    cut()
    scales()
