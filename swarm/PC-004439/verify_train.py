#!/usr/bin/env python3
"""Finite-matrix and exponent checks for TRAIN. All scales in natural logs."""
import os
for v in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[v]="1"
import numpy as np
from numpy.linalg import norm,svd
from math import log,exp,pi
from scipy.linalg import expm
from verify_encoder import basis,dense,reduced
from verify_response import response,pinch
from verify_sensitivity import minsep,spectrum
from verify_tangents import X,Z,Id,strings,local
from verify_channels import rotation
from verify_smooth import pauli_path
seed=443942
rng=np.random.default_rng(seed)

def layers(n,m,weight,marks):
    seq=[]
    for k in range(m):
        w=weight/(k+2)**2
        seq.extend([(x,x+1,Z,w,rng.uniform(1.,2.)) for x in range(n)])
        seq.extend([(x,x+2,np.kron(Z,Z),w*marks[x],rng.uniform(1.,2.)) for x in range(n-1)])
        seq.extend([(x,x+1,X,w,rng.uniform(1.,2.)) for x in range(n)])
    return seq

def suffix(n,seq,pos,left,right,cut=None):
    u=np.eye(2**n)
    a,b,P,w,_=seq[pos]
    A=w*local(n,a,b,P)
    for x,y,Q,s,z in seq[pos+1:]:
        if x<left or y>right or (cut is not None and x<cut<y): continue
        u=rotation(local(n,x,y,Q),s*z)@u
    return u@A@u.conj().T

def differentiation():
    worst=np.zeros(10)
    # Both right and left derivatives, cut comparisons and label concentration.
    for _ in range(10):
        n=4
        d=2**n
        cut=2
        marks=[.78,1.e-6,.54]
        seq=layers(n,5,.07,marks)
        V,W=basis(4),basis(4)
        def period(drop=False,pos=None,h=0.):
            u=np.kron(V,W)
            for j,(x,y,Q,s,z) in enumerate(seq):
                if drop and x<cut<y: continue
                u=rotation(local(n,x,y,Q),s*(z+(h if j==pos else 0)))@u
            return u
        U0=period(True)
        U=period()
        delta=sum(abs(s*z) for x,y,Q,s,z in seq if x<cut<y)
        worst[0]=max(worst[0],norm(U-U0,2)/delta)
        zz,T=spectrum(U0)
        gap=minsep(zz)
        z,B=spectrum(U,zz)
        worst[1]=max(worst[1],(gap-minsep(z))/(2*delta))
        cohs=[]
        for pos,(a,b,P,w,u) in enumerate(seq[:11]):
            if a<cut<b: continue
            A=suffix(n,seq,pos,0,n)
            A0=suffix(n,seq,pos,0,n,cut)
            worst[2]=max(worst[2],norm(A-A0,2)/(2*w*delta))
            h=.023
            worst[3]=max(worst[3],norm(period(pos=pos,h=h)-expm(-1j*h*A)@U,2))
            if b<=cut: cohs.append((pinch(U0,A0),pinch(U,A)))
        ds=np.array([(T.conj().T@q@T).diagonal().real for q,r in cohs])
        er=np.array([norm(r-q,2) for q,r in cohs])
        diff=np.max(np.abs(ds[:,:,None]-ds[:,None,:]),axis=0)
        threshold=diff[diff>1.e-10].min()
        probs=abs(T.conj().T@B)**2
        labels=diff<threshold*.5
        assert np.all(labels.sum(axis=0)==4)
        for j,psi in enumerate(B.T):
            el=np.array([np.vdot(psi,r@psi).real for q,r in cohs])
            errors=(ds-el[:,None])**2@probs[:,j]
            worst[4]=max(worst[4],max(errors/(er**2+1.e-27)))
            leakage=norm((T.conj().T@psi)[~labels[:,j]])**2
            worst[5]=max(worst[5],leakage*threshold**2/(16*sum(er**2)))
            for k in range(j):
                if not labels[j,k]: continue
                rho=reduced(psi.reshape(4,4).T.copy(),4)
                sigma=reduced(B[:,k].reshape(4,4).T.copy(),4)
                worst[6]=max(worst[6],.5/norm(rho-sigma,'nuc'))
        # response to a physical input covered at both scales
        D=np.kron(basis(4),np.eye(4))
        O=(D+D.conj().T)/2
        A=O-U@O@U.conj().T
        A0=O-U0@O@U0.conj().T
        dR=norm(response(U,A,O)-response(U0,A0,O),2)
        worst[7]=max(worst[7],dR*gap**2/(200*d*delta))
        H=basis(d)
        A=H@np.diag(rng.uniform(-1,1,d))@H.conj().T
        r=response(U,A,O)
        psi=basis(d)[:,0]
        pairing=lambda A: np.vdot(psi,response(U,A,O)@psi).real
        Wtest=basis(d)
        F=Wtest@np.diag(rng.uniform(-1,1,d))@Wtest.conj().T
        worst[8]=max(worst[8],abs(pairing(Id[0,0]*np.eye(d))))
        worst[9]=max(worst[9],abs(pairing(A+.81*F)-pairing(A)-.81*pairing(F)))
    print("cut and gap ratios, suffix ratio and differential error, label residual,"
          " leakage, hole, response, dual identity and linearity",worst)
    assert max(worst)<1.0001 and max(worst[[3,8,9]])<1.e-8

def crop_net():
    worst=np.zeros(6)
    for n in (3,4,5):
        seq=layers(n,9,.002,rng.uniform(.5,1,n-1))
        # local per-step time-integral bound
        v=6*.002*sum(1/(k+2)**2 for k in range(9))
        for i in (0,n//2,n-1):
            w=seq[i][3]
            A=suffix(n,seq,i,0,n)
            for M in (1,2):
                L,R=max(0,i-M),min(n,i+M+1)
                C=suffix(n,seq,i,L,R)
                worst[0]=max(worst[0],norm(A-C,2)/(w*2*(4*v)**M/(1-4*v)))
                psi,phi=basis(2**n).T[:2]
                H=dense(psi)-dense(phi)
                a,b,c=2**L,2**(R-L),2**(n-R)
                partial=np.einsum("ijkilk->jl",H.reshape(a,b,c,a,b,c))
                worst[1]=max(worst[1],norm(partial,"nuc")/norm(H,"nuc"))
                B=np.einsum("ijkilk->jl",C.reshape(a,b,c,a,b,c))/(a*c)
                worst[2]=max(worst[2],abs(np.trace(partial@B)-np.trace(H@C)))
                Q=basis(b)
                jitter=Q@np.diag(rng.uniform(-1,1,b))@Q.conj().T
                jitter-=np.eye(b)*np.trace(jitter)/b
                pert=jitter*1.e-6/norm(jitter,"nuc")
                worst[3]=max(worst[3],abs(np.trace((partial+pert)@B)-np.trace(partial@B))/(w*1.e-6))
                worst[4]=max(worst[4],abs(np.trace(H@A)-np.trace(partial@B))/(w*4*(4*v)**M/(1-4*v)))
                worst[5]=max(worst[5],abs(np.trace(partial)))
    print("crop, functional restriction ratio, pairing error, net and crop pairing ratios, trace",worst)
    assert max(worst)<1.000001 and max(worst[[2,5]])<1.e-10

def trial():
    worst=np.zeros(7)
    for m in (2,3):
        gates,paths,A,ps=pauli_path(m)
        # Degree two in each selected angle. Other rotations are small.
        for _ in range(15):
            q,t=basis(2**m).T[:2]
            H=dense(q)-dense(t)
            signal=np.array([np.trace(H@p).real for p in ps])
            j=np.argmax(abs(signal))
            worst[0]=max(worst[0],norm(H,"nuc")/(4**m*abs(signal[j])))
            path=paths[j]
            lenpath=len(path)
            rot=[]
            cost=0.
            for ix in [None]+path+[None]*5:
                prod=np.eye(2**m)
                for G in gates:
                    a=rng.uniform(1.e-6,2.e-6)
                    cost+=a
                    prod=rotation(G,a)@prod
                rot.append((prod,ix))
            def pair(theta):
                Y=rot[0][0]
                for l,(P,ix) in enumerate(rot[1:]):
                    if ix is not None:
                        Y=rotation(gates[ix],theta[l])@Y
                    Y=P@Y
                return np.trace(H@Y@A@Y.conj().T).real
            at=np.full(lenpath,pi/4)
            worst[1]=max(worst[1],abs(abs(pair(at))-abs(signal[j]))/(4*cost))
            if lenpath:
                fn=np.array([pair(np.r_[th,at[1:]]) for th in np.arange(11)*2*pi/11])
                worst[2]=max(worst[2],max(abs(np.fft.fft(fn)[3:-2])))
                # Numerical negative moment under the actual positive interval
                vals=np.array([pair(np.r_[th,at[1:]]) for th in np.linspace(.001,.002,111)])
                worst[3]=max(worst[3],np.mean((abs(pair(at))/abs(vals))**.125)*.001/200)
        # A simplified repeated random trial for finite rank at modest angles.
        C=[]
        seq=layers(m,10,.6,np.ones(m-1))
        rng.shuffle(seq)
        V=np.eye(2**m)
        for _ in range(len(ps)*5):
            C.append([np.trace(P@V@A@V.conj().T).real for P in ps[1:]])
            for G in gates:
                V=V@rotation(G,rng.uniform(.12,.27))
        ss=svd(C,compute_uv=False)
        print("qubits",m,"toy suffix differential smallest singular value",ss[-1])
        assert ss[-1]>1.e-8
        for i in range(20):
            F=rng.normal(size=len(ps)-1)
            worst[4]=max(worst[4],ss[-1]*norm(F)/(max(abs(np.array(C)@F))*len(C)**.5))
        # support-constrained pauli multiplier paths
        worst[5]=max(worst[5],max(map(len,paths.values()))/(100*m))
        worst[6]=max(worst[6],abs(np.trace(H)))
    print("Pauli signal and reference ratios, Fourier error, moment estimate, dual net,"
          " length and trace",worst)
    assert max(worst)<1.0001 and max(worst[[2,6]])<1.e-10

def powers():
    worst=np.zeros(15)
    for al in [.01,.15,.5,.8,.94,.99,.999,.99999]:
        eta=(1+max(al,.8))/2
        d=(.5+1/(1+al))/2
        a=(d*al+min(d*eta,1-d))/2
        b=(d+min(1-a,a/al))/2
        p=(1+a+b)/2
        beta=1/eta+(1/al-1/eta)/3
        rho=(beta+1/al)/2
        s=(1/rho+1/beta)/2
        eps=(s*rho-1)/2
        chi=(1+log(2)/log(1/d))/2
        worst[14]=max(worst[14],1/(2*d**chi))
        K=1000/(2*d-1)
        worst[:12]=np.maximum(worst[:12],[al*b/a,a/(d*eta),d/b,(a+b)/p,
                          p/(2*b),max(eta,p),1/(beta*eta),beta/rho,
                          rho*al,s*beta,(1+eps)/(s*rho),(5+K)/(2*d*K)])
        assert K*(2*d-1)>990
    # one parameter choice at finite log scales
    al=.5
    d,a,b,p,eta=.56,.35,.60,.975,.90
    for x in [1.e3,1.e4,1.e6]:
        lg=log(1.e4)+log(b*x)+log(50)+(a+b-p)*x # log cost/threshold
        worst[12]=max(worst[12],exp(lg))
    for M in [10,100,1.e4,1.e6]:
        logw=50*M*log(50*M)
        cost=np.logaddexp(log(100)+log(M)+50*M-logw,
                          50*M-logw+log(100))
        assert cost < -M*log(M)
        worst[13]=max(worst[13],(log(10.)+3*M*log(4)+2*log(M))/(40*M))
    print("strict exponent, trial moment, and net cost ratios",worst)
    assert max(worst)<1

if __name__=="__main__":
    print("seed",seed)
    differentiation()
    crop_net()
    trial()
    powers()
