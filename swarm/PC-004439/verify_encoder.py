#!/usr/bin/env python3
"""Two local subsystems, derivative coordinates, and stability of labels."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
from math import pi
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm,qr
from verify_tangents import strings,local,Z
from verify_sensitivity import spectrum,minsep
from verify_pulses import rand_her

seed=443927
rng=np.random.default_rng(seed)
def basis(d):
    q,_=qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))
    return q
def dense(v):
    return np.outer(v,v.conj())
def reduced(v,d):
    v=v.reshape(d,-1)
    return v@v.conj().T
def pair():
    worst=np.zeros(4)
    branches=np.zeros(2,int)
    for n,m in ((1,1),(2,2),(1,3),(3,1)):
        a,b=2**n,2**m
        d=a*b
        P=strings(n)
        Q=strings(m)
        for j in range(60):
            if n==m and j%2:
                u=basis(a)
                v=basis(b)
                A=u@v
                B=u@np.diag(np.exp(2j*pi*np.arange(a)/a))@v
                x,y=(A/a**.5).ravel(),(B/a**.5).ravel()
            else:
                x,y=basis(d).T[:2]
            r,s=reduced(x,a),reduced(y,a)
            f=norm(s-r,'nuc')
            t=y.reshape(a,b).T@x.reshape(a,b).conj()
            worst[0]=max(worst[0],abs(norm(t)**2-np.trace(r@s)))
            if f>1/(2*a):
                branches[0]+=1
                witness=max(abs(np.trace((r-s)@p)) for p in P)
                # Cauchy-Schwarz in Pauli coordinates gives max >= f/a
                worst[1]=max(worst[1],f/(a*witness))
            else:
                branches[1]+=1
                worst[2]=max(worst[2],1/(2*a*norm(t)**2))
                witness=max(abs(np.trace(t@q)) for q in Q)
                worst[3]=max(worst[3],norm(t)/(b**.5*witness))
            assert witness>1/(4*d*d)
    print("diagonal / transition cases",branches)
    print("overlap identity error and reduced-state witness ratios",worst)
    assert max(worst)<=1.00000001 and worst[0]<1.e-12 and min(branches)>0

def project(W,A):
    return W@np.diag((W.conj().T@A@W).diagonal())@W.conj().T

def labels():
    worst=np.zeros(7)
    # The first factor denotes exterior labels, the second and third the cores.
    d=16
    old=basis(d)
    A=[local(4,i,i+1,Z) for i in range(2)]
    fixed=[old@p@old.conj().T for p in A]
    P=[local(4,2,3,p) for p in strings(1)]
    for rep in range(40):
        cond=np.zeros((d,d),complex)
        cond1=cond.copy()
        for i in range(4):
            ran=slice(4*i,4*i+4)
            cond[ran,ran]=basis(4)
            cond1[ran,ran]=np.kron(basis(2),basis(2))
        for gates in (cond,cond1):
            pre=old@gates
            W=expm(1j*.001*rand_her(d))@pre
            errors=np.array([norm(A-project(W,A),2) for A in fixed])
            obs=np.array([(W.conj().T@A@W).diagonal().real for A in fixed])
            oldv=np.array([p.diagonal().real for p in A])
            for k,psi in enumerate(W.T):
                overlap=old.conj().T@psi
                weight=abs(overlap)**2
                diff=(oldv-obs[:,[k]])
                var=(diff**2)@weight
                worst[0]=max(worst[0],np.max(var/errors**2))
                near=np.max(abs(diff),axis=0)<.5
                worst[1]=max(worst[1],np.sum(weight[~near])/(4*np.sum(errors**2)))
                idx=np.where(near)[0]//4
                assert len(idx)==4 and np.all(idx==k//4)
                z=overlap*near
                z/=norm(z)
                worst[2]=max(worst[2],norm(z-overlap)/(2*np.sqrt(np.sum(weight[~near]))))
            # When the singly restored reference is pure on the first core
            # after fixing the exterior, compare both pinching maps.
            if gates is not cond1:
                continue
            obs=[old@p@old.conj().T for p in P]
            errors=[norm(project(pre,o)-project(W,o),2) for o in obs]
            total=sum(z**2 for z in errors)
            vals=np.array([(pre.conj().T@o@pre).diagonal() for o in obs])
            for k,psi in enumerate(W.T):
                weight=abs(pre.conj().T@psi)**2
                vo=np.array([psi.conj()@o@psi for o in obs])
                e2=np.sum(abs(vo[:,None]-vals)**2,axis=0)
                worst[3]=max(worst[3],e2@weight/total)
                worst[4]=max(worst[4],min(e2)/total)
                def red(v):
                    return reduced((old.conj().T@v).reshape(4,2,2).transpose(1,0,2),2)
                r=red(psi)
                r0=red(pre[:,np.argmin(e2)])
                worst[5]=max(worst[5],norm(r-r0,'nuc')/np.sqrt(total))
                worst[6]=max(worst[6],(1-np.trace(r@r0).real)/np.sqrt(total))
    print("variance, outside label, vector, sum, witness, reduced trace norm and purity ratios",worst)
    assert max(worst)<1.000001

def small_gap():
    # Numerical coarea by chord bins. Check the Laurent degree and velocity
    # formula independently. P8 is also tested in verify_curvature.
    worst=np.zeros(6)
    for d in (2,4):
        P=np.kron(Z,np.eye(d//2))
        D=basis(d)
        delta=.72
        A=delta*D@P@D.conj().T
        V=basis(d)
        def U(u):
            return (np.cos(u*delta)*np.eye(d)-1j*np.sin(u*delta)*A/delta)@V
        def f(x):
            m=U(x/delta)
            return np.linalg.det(np.kron(m,m.conj())-np.exp(.4j)*np.eye(d*d))
        L=10*d*d
        a=np.fft.fft(np.array([f(2*pi*k/L) for k in range(L)]))/L
        worst[0]=max(worst[0],max(abs(a[2*d*d+1:-2*d*d]))/(1+max(abs(a))))
        bins=128
        hist=np.zeros(bins)
        reps=2048
        curv=0.
        i,j=np.where(~np.eye(d,dtype=bool))
        for it in range(reps):
            u=(it+.5)*2/reps-1.
            z,Q=spectrum(U(u))
            B=Q.conj().T@A@Q
            dv=np.real(B.diagonal())
            r=z[i]/z[j]
            hist+=np.histogram(np.angle(r),range=(-pi,pi),bins=bins,
                               weights=abs(dv[i]-dv[j]))[0]*2/reps
            curv+=np.sum(abs(B[i,j])**2/abs(z[i]-z[j]))*4/reps
            if it%97==0:
                gap=minsep(z)
                step=min(1.e-6,gap*1.e-5)
                w,R=spectrum(U(u+step),z)
                v,S=spectrum(U(u-step),z)
                worst[1]=max(worst[1],max(abs(-np.angle(w/v)/2/step-dv)))
                worst[2]=max(worst[2],max(norm(dense(q)-dense(p),2)
                                          for q,p in zip(Q.T,R.T))*gap/(2*step))
                worst[3]=max(worst[3],norm(U(u+step)-U(u),2)/step)
        worst[4]=max(worst[4],curv/(2*d+2*(1+1/pi)*d*d))
        worst[5]=max(worst[5],max(hist)*bins/(2*pi*4*d**4))
    print("Fourier tail, velocity error, projector, step, curvature and binned coarea ratios",worst)
    assert max(worst)<1.000001 and max(worst[:2])<1.e-7
if __name__=="__main__":
    print("seed",seed)
    pair()
    labels()
    small_gap()
