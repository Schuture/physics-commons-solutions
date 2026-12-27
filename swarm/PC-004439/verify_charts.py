#!/usr/bin/env python3
"""Independent Ising rotations, lifting increments through local coordinates."""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import numpy as np
from numpy.linalg import norm,svd,solve
from scipy.linalg import block_diag
from math import pi,exp,log
from verify_tangents import strings,local,X,Y,Z,Id
from verify_channels import rotation
from verify_encoder import basis,dense
seed=443931
rng=np.random.default_rng(seed)
def axes(q):
    if q==1: return [X,Z]*3
    res=[]
    for j in range(q-1):
        res.extend([local(q,j,j+1,X),local(q,j,j+1,Z),
                    local(q,j+1,j+2,X),local(q,j+1,j+2,Z),
                    local(q,j,j+2,np.kron(Z,Z))]*16)
    return res
def orbits():
    q=2
    ps=strings(q)
    found=set()
    # close all possible subsets of this fixed list, mod signs
    for k in range(1,len(ps)):
        found={k}
        for P in axes(q):
            cp=found.copy()
            for idx in found:
                A=ps[idx]
                if norm(P@A-A@P)<1.e-10: continue
                U=rotation(P,pi/4.)
                B=U@A@U.conj().T
                j=next(j for j,V in enumerate(ps) if abs(np.trace(B@V))>3.9)
                cp.add(j)
            found=cp
        assert len(found)==15
    print("all two-site sources reach",len(found),"nonidentity axes")
    for q in (1,2,3):
        C=axes(q)
        trials=3*(4**q-1)
        a=local(q,0,1,Z)
        w=[output(C,q) for i in range(trials)]
        v=rng.uniform(-.7,.7,trials)
        U,A=bundle(v,q,w)
        z=svd(A,compute_uv=False)
        assert z[-1]>1.e-7
        h=1.e-5
        r=rng.normal(size=trials)
        r/=norm(r)
        W,_=bundle(v+h*r,q,w)
        Y,_=bundle(v-h*r,q,w)
        P=np.array(strings(q)[1:])
        B=np.einsum("i,ijk->jk",A@r,P)
        err=norm(1j*(W-Y)@U.conj().T/(2*h)-B,2)
        print("q",q,"minimum singular %.6g"%z[-1],"left differential error %.6g"%err)
        assert err<1.e-7

def output(G,q):
    u=np.eye(2**q)
    for g in G:
        u=rotation(g,rng.uniform(-.3,.3))@u
    return u
def bundle(v,q,w):
    d=2**q
    P=np.array(strings(q)[1:])
    a=local(q,0,1,Z)
    U=np.eye(d)
    mat=[]
    for b,y in reversed(list(zip(w,v))):
        V=U@b
        mat.append(.4*V@a@V.conj().T)
        U=V@rotation(a,.4*y)
    A=P.reshape(d*d-1,-1).conj()@np.array(mat[::-1]).reshape(len(v),-1).T/d
    return U,A.real
def charts():
    worst=np.zeros(9)
    for q in (1,2):
        d=2**q
        P=np.array(strings(q)[1:])
        phi=axes(q)
        width=2*(d*d-1)
        G=[[output(phi,q) for j in range(width)] for _ in range(2)]
        y=rng.uniform(-.5,.5,(2,width)).ravel()
        p=P[-2]
        def data(y):
            x1,A=bundle(y[:width],q,G[0])
            x2,B=bundle(y[width:],q,G[1])
            return x1,x2,block_diag(A,B)
        def vector(y):
            x1,x2,L=data(y)
            Q=np.array([-p,x2@p@x2.conj().T])
            c=(P.reshape(d*d-1,-1).conj()@Q.reshape(2,-1).T/d).real.T.ravel()
            v=L.T@solve(L@L.T,c)
            worst[0]=max(worst[0],norm(L@v-c))
            worst[1]=max(worst[1],norm(v)*svd(L,compute_uv=False)[-1]/norm(c))
            return v
        x1,x2,B=data(y)
        sig=svd(B,compute_uv=False)[-1]
        u=.001*sig**2
        def flow(y,u):
            a=vector(y)
            b=vector(y+.5*u*a)
            c=vector(y+.5*u*b)
            d=vector(y+u*c)
            return y+u*(a+2*b+2*c+d)/6
        z=flow(y,u)
        z1,z2,C=data(z)
        R=rotation(p,u)
        worst[2]=max(worst[2],norm(z1-R.conj().T@x1))
        worst[3]=max(worst[3],norm(z2-x2@R))
        worst[4]=max(worst[4],norm(z2@z1-x2@x1))
        worst[5]=max(worst[5],norm(flow(z,-u)-y))
        worst[6]=max(worst[6],norm(B-C,2)/(sig/2))
        # Local finite difference Jacobian for the small example
        if q==1:
            h=1.e-5
            D=np.array([(flow(y+h*j,u)-flow(y-h*j,u))/(2*h) for j in np.eye(len(y))])
            jac=abs(np.linalg.det(D))
            worst[7]=max(worst[7],max(jac,1/jac)/2)
            worst[8]=max(worst[8],max(abs(z-y))/(1-max(abs(y))))
    print("right inverse, size, both target rotations, unchanged product, inverse, rank,"
          " Jacobian and displacement ratios/errors",worst)
    assert max(worst)<1.000001 and max(worst[[0,2,3,4,5]])<1.e-9

def witness():
    worst=np.zeros(5)
    for q in (1,2):
        d=2**q
        ps=np.array(strings(q))
        for _ in range(15):
            V,W=basis(d),basis(d)
            U=np.kron(V,W)
            x,y=basis(d*d).T[:2]
            F=U.conj().T@(dense(x)-dense(y))@U
            O=F.copy()
            L=np.trace(O.reshape(d,d,d,d),axis1=1,axis2=3)/d
            R=np.trace(O.reshape(d,d,d,d),axis1=0,axis2=2)/d
            joint=O-np.kron(L,np.eye(d))-np.kron(np.eye(d),R)
            coords=ps.reshape(len(ps),-1).conj()
            matrix=F.reshape(d,d,d,d).transpose(0,2,1,3).reshape(d*d,d*d)
            c=coords@matrix@coords.T
            worst[0]=max(worst[0],norm(L,2),norm(R,2))
            j,k=np.unravel_index(np.argmax(abs(c[1:,1:])),(len(ps)-1,len(ps)-1))
            A,B=ps[j+1],ps[k+1]
            test=abs(np.trace(joint@F))
            val=abs(np.trace(np.kron(A,B)@F))
            worst[1]=max(worst[1],test/(d**4*val))
            # Output effects of a constant number of tiny right rotations.
            eps=.001
            a,b=rng.uniform(-eps,eps,2)
            S,T=rotation(ps[-2],a),rotation(ps[-3],b)
            value=abs(np.trace(np.kron(S@A@S.conj().T,T@B@T.conj().T)@F))
            worst[2]=max(worst[2],abs(value-val)/(8*eps))
            zz=local(q,q-1,q,Z)
            def choices(Q):
                for p in ps:
                    for r in ps:
                        D=rotation(p,pi/4)@rotation(r,pi/4)
                        if abs(np.trace(Q@D@zz@D.conj().T))>=.99*d:
                            return p,r
                raise AssertionError("two rotations")
            a,b=choices(A)
            e,f=choices(B)
            def func(t):
                L=rotation(a,t[0])@rotation(b,t[1])
                R=rotation(e,t[2])@rotation(f,t[3])
                return np.trace(np.kron(L@zz@L.conj().T,R@zz@R.conj().T)@F)
            worst[3]=max(worst[3],abs(val-abs(func([pi/4]*4))))
            for j in range(4):
                t=rng.normal(size=4)
                z=np.eye(4)[j]
                fft=np.fft.fft([func(t+z*(2*pi*u/11)) for u in range(11)])/11
                worst[4]=max(worst[4],max(abs(fft[3:-2])))
    print("marginals, joint, rotation, quarter witness and Fourier ratios/errors",worst)
    assert max(worst)<1.000001 and max(worst[3:])<1.e-10
def bounds():
    worst=np.zeros(4)
    for q in range(1,150):
        m=10000*16**q
        logcost=log(m)+log(100*q)
        T=50.
        # crude exponents on the trial estimates
        a=10000*16**q
        F=4**q
        worst[0]=max(worst[0],F*1000010/(a*(1.e6/8-9000.)))
        worst[1]=max(worst[1],logcost/(10*q*T))
        worst[2]=max(worst[2],(1+q)**3/exp(3*q))
        worst[3]=max(worst[3],(1.e8*(q*q+1))*exp(-22*q))
    print("full list net, time count, coverage cost and chart small-parameter ratios",worst)
    assert max(worst)<1.
if __name__=="__main__":
    print("seed",seed)
    orbits()
    charts()
    witness()
    bounds()
