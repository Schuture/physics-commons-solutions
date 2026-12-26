#!/usr/bin/env python3
"""Finite tests of the SL(2) hierarchy in mirrors.md. No infinite spectrum inferred."""
import os
for k in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"]:os.environ[k]="1"
import numpy as np
import scipy.linalg as la
from scipy.optimize import minimize,root
from itertools import product
r=np.random.default_rng(6728974)
stats={}
def check(k,x,y):
    z=np.array(x)/np.array(y)
    v=float(z.max())
    assert np.isfinite(v) and v<=1+1.e-8,(k,v)
    n,b=stats.get(k,(0,0.))
    stats[k]=n+z.size,max(b,v)
def close(k,x,y,tol=1.e-8):
    check(k,abs(x-y),tol*np.maximum(1.,abs(y)))
J=np.array([[0.,1.],[-1.,0.]])
I=np.eye(2)
def prop(s,t):
    return la.expm(t*np.array([[0.,1.],[-s,0.]]))
def mat():
    a,b,c=r.normal(size=3)*.53
    return la.expm([[a,b],[c,-a]])
def tr(X):return np.trace(X,axis1=-2,axis2=-1)
def transf(C,X):
    return C.T@X@C
def Frot(a,b):
    return la.expm([[a,b],[b,-a]])
def norm(X):
    return np.sqrt(np.sum(X**2,axis=(-1,-2)))
def balanced(X):
    def obj(u):
        B=Frot(*u)
        return np.log(np.sum(tr(transf(B,X))**2))
    sol=minimize(obj,[0.,0.],tol=1.e-11)
    def grad(u):
        Y=transf(Frot(*u),X)
        a=np.einsum('i,ijk->jk',tr(Y),Y)/np.sum(tr(Y)**2)
        return [a[0,0]-.5,a[0,1]]
    B=Frot(*root(grad,sol.x).x)
    Y=transf(B,X)
    l2=np.sum(tr(Y)**2)
    close("balanced covariance",np.einsum('i,ijk->jk',tr(Y),Y)/l2,I/2,1.e-6)
    return B,Y,l2
def site_tests():
    gx,gw=np.polynomial.legendre.leggauss(12)
    for _ in range(60):
        n=int(r.integers(1,7))
        d=r.uniform(.002,1./64)
        end=r.uniform(1.,2.)
        w=d*end/1000.
        s=r.uniform(-2.,2.)
        X=[]
        for j in range(n):
            B=mat()
            arr=[]
            for shift in [0.,d*end]:
                t=shift+(1.+gx)*w/2
                v=np.array([prop(s,z)[0]@B for z in t])
                # A nonnegative pulse with integral equal to 2/3 of the interval.
                C=(v.T*(gw*(1.-gx**2)))@v*w/2.
                arr.append(C)
                X.append(C)
                check("per-site determinant",max(la.det(C),0.),1.e-10*d**4)
            A=sum(arr)
            check("paired determinant",1.e-8*d**4,la.det(A))
            check("paired trace",1.e-9*d**3*la.norm(B)**2,tr(A))
            check("scale cost lower",1.e-8*d**4,sum(tr(Z)**2 for Z in arr))
            check("Wronskian upper",abs(prop(s,d*end)[0,1]),2*d*end)
            check("Wronskian lower",d*end/2,abs(prop(s,d*end)[0,1]))
        X=np.array(X)
        B,Y,l2=balanced(X)
        check("site anisotropy",np.sum(np.maximum(0.,np.linalg.det(Y))),.01*l2)
        # Angular test traces on an arbitrary probability on the projective line.
        for rep in range(12):
            a=r.uniform(0,2*np.pi,1+rep)
            m=r.random(len(a));m/=m.sum()
            w=np.column_stack((np.cos(a),np.sin(a)))
            fp=np.stack([np.cos(2*a),np.sin(2*a),np.cos(4*a),np.sin(4*a)])
            vals=np.einsum('j,ij,jk,akl,jl->ia',m,fp,w,Y,w)
            check("harmonic separation",.005*l2,np.max(np.sum(vals**2,axis=1)))
            z=.0004/np.sqrt(l2)
            # One actual collection of signs using the first variation.
            sg=np.sign(vals[np.argmax(np.sum(vals**2,axis=1))])
            sg[sg==0]=1.
            H=sum(c*C for c,C in zip(sg,Y))
            U=la.expm(z*J@H)
            out=w@U.T
            diff=np.angle((out[:,0]+1.j*out[:,1])*np.exp(-1.j*a))
            err=diff+z*np.einsum('ij,jk,ik->i',w,H,w)
            check("angle first variation",abs(err),10.*(z*la.norm(H))**2)
            f=np.array([np.sin(2*a)/2,-np.cos(2*a)/2,np.sin(4*a)/4,-np.cos(4*a)/4])
            t=a+diff
            g=np.array([np.sin(2*t)/2,-np.cos(2*t)/2,np.sin(4*t)/4,-np.cos(4*t)/4])
            check("angular displacement",.02*z*np.sqrt(l2),np.max(abs((g-f)@m)))
def recurrence():
    T=180
    for k in range(45):
        B=mat()
        P=mat()
        h=r.uniform(-.04,.04)
        if k%3==0:A=np.diag(np.exp([h,-h]))
        elif k%3==1:A=prop(r.uniform(.05,1.),r.uniform(0.,2.))
        else:A=np.array([[1.,h],[0.,1.]])
        A=la.solve(P,A@P)
        G=np.array([np.linalg.matrix_power(A,i)@B for i in range(T)])
        Z=np.array([mat()[0] for _ in range(4)])
        X=np.einsum("ij,ik->ijk",Z,Z)
        q=np.array([sum(tr(transf(F,X))**2) for F in G])
        for i in range(T):
            e=1 if i<T//2 else -1
            for b in (1,2,5,10):
                close("transfer recurrence",G[i],tr(np.linalg.matrix_power(A,b))*G[i+e*b]-G[i+2*e*b],3.e-6)
                check("two-step trace weights",q[i],648.*(q[i+e*b]+q[i+2*e*b]))
        # The estimate uses the length of the segment with small trace.
        # A stronger guess 20/T failed already for hyperbolic examples.
        H=0
        for g in range(1,T//4):
            if abs(tr(np.linalg.matrix_power(A,g)))>3.:break
            H=g
        check("repeated site bound",q.max(),1296.*q.sum()/H)
        stats["observed peak weight times 1/40"]=(k+1,max(stats.get("observed peak weight times 1/40",(0,0.))[1],T*q.max()/(40.*q.sum())))
def signs():
    # Pulse integrals from constant time pieces. Check the exact perturbed
    # transfer against the ordered expansion, in a nontrivial gauge.
    for j in range(18):
        Z=mat()
        s=r.uniform(.15,1.8)
        t=.14
        A=prop(s,t)
        x,w=np.polynomial.legendre.leggauss(14)
        v=np.array([prop(s,(1+z)*t/2)[0] for z in x])
        C=(v.T*w)@v*t/2
        X=[]
        B=Z.copy()
        for i in range(8):
            X.append(transf(B,C))
            B=A@B
        X=np.array(X)
        lam=la.norm(tr(X))
        z=.003/lam
        F=J@X
        U=np.stack([prop(s-z,t),prop(s+z,t)])
        allS=np.array(list(product([-1,1],repeat=8)))
        Y=np.einsum('ij,jab->iab',allS,X)
        var=np.einsum('iab,icd->abcd',Y,Y)/len(Y)
        close("exact sign covariance",var,np.einsum('iab,icd->abcd',X,X))
        mats=np.stack([Z]*len(Y))
        for i in range(8):mats=U[(allS[:,i]+1)//2]@mats
        V=la.inv(B)@mats
        close("gauge determinant",np.linalg.det(V),1.)
        check("nonlinear quadratic error",norm(V-I-z*J@Y),10.*(lam*z)**2)
        check("linear concentration scale",norm(J@Y),np.sqrt(8.)*lam)
        # Group in two children of four, flip one common sign in each.
        for sg in [1,-1]:
            L=X[:4];R=X[4:]
            S=allS[:,::2]
            Q=sg*np.einsum('ij,jab->iab',S,L)+np.einsum('ij,jab->iab',allS[:,1::2],R)
            cov=np.einsum('iab,icd->abcd',Q,Q)/len(Q)
            close("parent covariance rule",cov,var)
        # A finite sign martingale with a predictable coefficient in [0,1].
        h=np.zeros(len(Y))
        for i in range(8):
            h+=allS[:,i]*np.cos(h+i)
        for t in np.linspace(-1.,1.,15):
            check("stopped sign mgf",np.mean(np.exp(t*h)),np.exp(4.*t*t))
def cut():
    for _ in range(200):
        A=mat()@mat()
        x=r.normal(size=2)
        close("middle-copy identity",A@x+la.solve(A,x),tr(A)*x)
        check("middle-copy cut",abs(tr(A))*la.norm(x),la.norm(A@x)+la.norm(la.solve(A,x)))
        D=A-I
        close("periodic mismatch",la.det(D),2-tr(A))
        if la.norm(A,2)>2.:
            check("periodic trial",la.svdvals(D)[-1],(2+abs(tr(A)))/(la.norm(A,2)-1))
        u=mat()
        gs=[I,u,A]
        G=np.array([la.norm(H,2) for H in gs])
        Gmax=max(la.norm(b@la.inv(a),2) for a in gs for b in gs)
        check("prefix to segment",Gmax,G.max()**2)
def scales():
    # Use logarithms to cover the very large asymptotic thresholds.
    for L in (1.e6,1.e7,1.e9,1.e12):
        h=np.log(L)
        j=int(np.ceil((L+1400*h)/(1400*h)))
        check("depth",float(j),L)
        check("time overhead",j*np.log1p(4/L**2),np.log(2.))
        check("last threshold",L+1400*h,j*1400*h)
        check("cell side",L+201*h+j*1400*h,2*L+3002*h)
        check("large labels",234*h,238*h)
        check("small labels",(201+1100+1400+34+2)*h,2740*h)
        check("total labels",(238*2+2740+1)*h,3250*h)
        check("grazing cost",2*238,2*300)
        check("mirror probability exponent",np.exp(-20*h)*L*10000,1.)
if __name__=="__main__":
    site_tests()
    recurrence()
    signs()
    cut()
    scales()
    for k,(n,v) in sorted(stats.items()):
        print(f"{k:35s} n={n:6d} max ratio={v:.9g}")
    print("PASS")
