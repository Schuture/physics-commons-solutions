#!/usr/bin/env python3
"""Small tests of branch matching and local perturbation series in LOGARITHM."""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
from math import pi,log,ceil,exp
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm
from verify_hierarchy import configs, X, Z, Id, unitary, tensor, tr2, gap
from verify_sensitivity import spectrum
seed=443953
rng=np.random.default_rng(seed)

def op(A):
    return norm(A,2)

def lifted(u,labels,W0):
    z,Q=spectrum(u,np.exp(-1j*labels))
    v=np.diag(W0.conj().T@Q)
    W=Q*np.conj(v/abs(v))
    out=labels-np.angle(z*np.exp(1j*labels))
    H=(W*out)@W.conj().T
    return H,W,out

def joins():
    # Complete tree of lifts, intentionally including eigenvalues outside the first zone.
    data=np.zeros(8)
    zone=0
    for trial in range(17):
        N=4
        g=rng.uniform(.1,.37,N)
        h=rng.uniform(-pi,pi,N)
        bonds=np.zeros(N-1)
        def rec(a,b):
            nonlocal zone
            if a+1==b:
                H,W,d=lifted(unitary(h[a:b],[],g[a:b]),h[a]*np.array([1.,-1.]),Id)
                return H,W,d
            m=(a+b)//2
            Hl,L,x=rec(a,m)
            Hr,R,y=rec(m,b)
            old=np.kron(Hl,np.eye(len(y)))+np.kron(np.eye(len(x)),Hr)
            W0=np.kron(L,R)
            labels=(x[:,None]+y).ravel()
            z0=np.exp(-1j*labels)
            n=b-a
            gap0=gap(z0)
            d=gap0*rng.uniform(.00001,.018)
            bonds[m-1]=d
            u=unitary(h[a:b],bonds[a:b-1],g[a:b])
            H,W,lift=lifted(u,labels,W0)
            dim=2**n
            zone=max(zone,np.max(abs(lift))/pi)
            delta=op(u-(W0*z0)@W0.conj().T)
            data[0]=max(data[0],op(expm(-1j*H)-u))
            data[1]=max(data[1],max(abs(lift-labels))/(2*delta))
            data[2]=max(data[2],op(W-W0)*gap0/(4*dim**.5*delta))
            data[3]=max(data[3],op(H-old)/(2*delta+2*op(old)*op(W-W0)))
            Y=np.kron(tensor([X for i in range(m-a)]),np.eye(len(y)))
            s=.39
            a1=expm(-1j*s*H)
            a2=expm(-1j*s*old)
            evo=lambda A:A.conj().T@Y@A
            data[4]=max(data[4],op(evo(a1)-evo(a2))/(2*s*op(H-old)))
            data[5]=max(data[5],op(H)/(4*pi*n))
            # The spectral shift term is diagonal in the new coordinates.
            A=W@np.diag(lift-labels)@W.conj().T
            data[6]=max(data[6],op(H-W@W0.conj().T@old@W0@W.conj().T-A))
            data[7]=max(data[7],op(A)/(2*delta))
            return H,W,lift
        rec(0,4)
    print("tree exp err, shift, basis, lift increment, flow, energy, transport err, diagonal increment")
    print(" ".join("%.3g"%v for v in data),"max unwrapped/pi %.3f"%zone)
    assert zone>1 and data[0]<1.e-11 and data[6]<1.e-11 and np.max(data)<1

def polynomial(h,J,K):
    # Truncated matrix power series for (9) and (12).
    n=len(h)
    D=2**n
    spins=configs(n)
    e=spins@h+(spins[:,1:]*spins[:,:-1])@J
    I=np.eye(D)
    def const(a):
        b=np.zeros((K+1,D,D),complex)
        b[0]=a
        return b
    def mul(a,b):
        c=np.zeros_like(a)
        for l in range(K+1):
            for k in range(l+1):
                c[l]+=a[k]@b[l-k]
        return c
    def exponential(a):
        assert op(a[0])==0
        term=const(I)
        r=term.copy()
        for k in range(1,K+1):
            term=mul(a,term)/k
            r+=term
        return r
    def logarithm(a):
        q=a-const(I)
        assert op(q[0])<1e-10
        term=const(I)
        r=np.zeros_like(a)
        for k in range(1,K+1):
            term=mul(q,term)
            r+=((-1)**(k-1)/k)*term
        return r
    def pin(a):
        return a*I
    def adj(a):
        return a.transpose((0,2,1)).conj()
    def inverse(d,v):
        # Solve a*(1-exp(-i Delta))=v entry by entry in the ring of series.
        E0=e[:,None]-e
        d0=np.diagonal(d,axis1=1,axis2=2)
        diff=d0[:,:,None]-d0[:,None,:]
        ex=np.zeros_like(v)
        ex[0]=np.exp(-1j*E0)
        for k in range(1,K+1):
            ex[k]=sum(-1j*l*diff[l]*ex[k-l] for l in range(1,k+1))/k
        a=np.zeros_like(v)
        for k in range(1,K+1):
            a[k]=(v[k]+sum(ex[l]*a[k-l] for l in range(1,k+1)))*(1-I)/(1-ex[0]+I)
        return a
    V=const(np.zeros((D,D)))
    V[1]=sum(tensor([X if k==l else Id for l in range(n)]) for k in range(n))
    S=const(I)
    d=const(np.diag(e))
    k=0
    while (1<<k)<=K:
        A=inverse(d,V)
        assert np.max(abs(A-adj(A)))<1e-6
        S=mul(S,exponential(-1j*A))
        P=pin(V)
        d=d+P
        r=mul(exponential(1j*A),exponential(-1j*V))
        r=mul(r,exponential(-1j*(A-V+P)))
        V=1j*logarithm(mul(r,exponential(1j*P)))
        k+=1
        assert np.max(abs(V[:1<<k]))<1e-5
    H=mul(mul(S,d),adj(S))
    Z0=np.diag(spins[:,n//2])
    Q=mul(mul(S,const(Z0)),adj(S))
    B=mul(mul(adj(S),const(Z0)),S)
    T=mul(mul(S,pin(B)),adj(S))
    return e,Z0,H,Q,T

def jet_checks():
    def evalpoly(g,p):
        return sum(g**k*v for k,v in enumerate(p))
    h=np.array([-1.748,.842,2.29])
    J=np.array([.21,.47])
    e,Z0,H,Q,T=polynomial(h,J,4)
    z0=np.exp(-1j*e)
    theta=h[1]+configs(2)@J
    c=np.mean(1/np.sin(theta)**2)
    x=Z0.shape[0]
    A=np.zeros_like(Z0,dtype=complex)
    B=np.zeros_like(A)
    for i in range(x):
        for k in range(3):
            j=i^(1<<k)
            d=e[i]-e[j]
            A[i,j]=1/(1-np.exp(-1j*d))
            B[i,j]=1j*d*A[i,j]
    print("first coefficient errors %.3g %.3g %.3g"%(op(T[1]-Q[1]),op(T[1]+1j*(A@Z0-Z0@A)),op(H[1]-B)))
    assert op(H[1]-B)<1e-11 and op(T[1]-Q[1])<1e-11
    assert abs(tr2(T[1])-c)<1e-9
    assert all(abs(np.trace(T[k]@Z0))<1e-8 for k in (1,3))
    r=[]
    for g in (.012,.006,.003):
        u=unitary(h,J,[g]*3)
        H0,W,_=lifted(u,e,np.eye(x))
        P=(W*np.diag(W.conj().T@Z0@W))@W.conj().T
        q=W@Z0@W.conj().T
        r.append([op(H0-evalpoly(g,H)),op(q-evalpoly(g,Q)),op(P-evalpoly(g,T)),abs(tr2(P-Z0)/g**2-c)])
        print("g %.3g degree-four error H,Q,E and error of loss/g^2"%g,*("%.3g"%v for v in r[-1]))
    ratios=np.array(r[:-1])/r[1:]
    assert (ratios[:,0:3]>23).all() and (ratios[:,3]>3.5).all()
    # An extra site on each end cannot change a local first-order coefficient.
    _,_,HH,QQ,TT=polynomial(np.r_[.18,h,.769],np.r_[.37,J,-.03],2)
    extend=lambda O:tensor([Id,O,Id])
    checks=[op(QQ[1]-extend(Q[1])),op(TT[1]-extend(T[1])),
            op(HH[1]@extend(Z0)-extend(Z0)@HH[1]-extend(H[1]@Z0-Z0@H[1]))]
    print("first-order locality discrepancies",*("%.3g"%v for v in checks))
    assert max(checks)<1.e-10

def scale_checks():
    # Check orders via analytic logs, without instantiating boxes of these sizes.
    eta=.76
    beta=.86
    zeta=.06
    sigma=.94
    chi=1.5
    for x in (130.,170.,260.,350.):
        t=exp(x)
        h=exp(eta*x)
        k=h/log(2)+2
        b=exp(zeta*x)
        w=exp(beta*x)
        kappa=w/3-3*k*b
        short=ceil(120*t/w)
        countlog=h+(short+2)*log(4)+log(k)
        assert kappa>w/4 and kappa>16*b
        assert countlog<exp(sigma*x)/2 and short*kappa>22*t
        assert kappa*2>3*short*b
        assert h**chi>t*exp(.05*x)
        # union bound at r>t/40 in (8), with epsilon=1/8
        logratio=1.25*log(2)-b+log(1+exp(-b))
        assert h+log(k)+t/40*logratio<-.01*t*b
        print("log t %.0f kappa/w %.5f tail/t %.4f count/sigma %.3g long/(t log b) %.5f"%
              (x,kappa/w,short*kappa/t,countlog/exp(sigma*x),(h+log(k)+t/40*logratio)/(t*b)))
    # one-dimensional truncated reciprocal comparison, making the lower bound near pi explicit
    for t in (6.,12.,21.,42.):
        v=np.linspace(-.05*t,log(.5),8000)
        s=np.exp(v)
        x=2*(pi-s)
        ratio=abs(x/(1-np.exp(-1j*x)))
        assert np.min(ratio*s)>1.
        # Numerical midpoint integration of a log-weighted reciprocal near a resonance
        low=exp(-t)
        a=np.linspace(-t,log(pi/2),30001)
        y=np.exp(a[:-1]+.5*(a[1]-a[0]))
        val=(a[1]-a[0])*np.sum(y/np.maximum(low,np.sin(y)))
        assert t<val<2*t
        print("t %.0f min lifted coefficient times distance %.5f truncated reciprocal/t %.5f"%(t,min(ratio*s),val/t))
if __name__=="__main__":
    print("seed",seed)
    joins()
    jet_checks()
    scale_checks()
