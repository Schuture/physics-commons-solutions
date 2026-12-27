#!/usr/bin/env python3
"""Realizations of separated-spin observables from X, Z and ZZ slots.
All examples small. No statistical inference on an asymptotic spectrum.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import itertools
from math import comb,pi,sqrt,exp,log
import numpy as np
from numpy.linalg import norm,svd,lstsq
from verify_tangents import X,Y,Z,Id,local,tensor
seed=443930
rng=np.random.default_rng(seed)
def rotation(mat,x):
    return np.cos(x)*np.eye(len(mat))-1j*np.sin(x)*mat
def tables(n):
    Xs=[local(n,j,j+1,X) for j in range(n)]
    Zs=[local(n,j,j+1,Z) for j in range(n)]
    C=[]
    for j in range(n):
        C+= [tensor([X]*j+[a]+[Id]*(n-j-1)) for a in (Z,Y)]
    G=[1j*a@b for a,b in zip(C,C[1:])]
    T=[1j*C[u]@C[v]@C[w] for u,v,w in itertools.combinations(range(2*n),3)]
    return Xs,Zs,C,G,np.array(T)
def coord(A,T):
    d=len(A)
    return T.reshape(len(T),-1).conj()@A.ravel()/d
def size_tests():
    worst=np.zeros(5)
    for n in (2,3,4,5):
        Xs,Zs,C,G,T=tables(n)
        d=2**n
        eye=np.eye(d)
        for i,j in itertools.product(range(2*n),repeat=2):
            err=C[i]@C[j]+C[j]@C[i]-2*(i==j)*eye
            worst[0]=max(worst[0],np.max(abs(err)))
        for j,Q in enumerate(G):
            x=j//2
            desired=Xs[x] if j%2==0 else Zs[x]@Zs[x+1]
            worst[1]=max(worst[1],min(norm(Q-s*desired) for s in (-1,1)))
        U=T.reshape(len(T),-1)
        worst[2]=max(worst[2],np.max(abs(U@U.conj().T/d-np.eye(len(T)))))
        assert norm(T[0]-Zs[1])<1.e-14
        for idx,target in enumerate(itertools.combinations(range(2*n),3)):
            B=Zs[1]
            for source,dest in zip((2,1,0),reversed(target)):
                for k in range(source,dest):
                    R=rotation(G[k],pi/4)
                    B=R@B@R.conj().T
            worst[3]=max(worst[3],min(norm(B-s*T[idx]) for s in (-1.,1.)))
        for m in range(10):
            W=rotation(G[int(rng.integers(len(G)))],rng.normal())
            B=W@T[int(rng.integers(len(T)))]@W.conj().T
            worst[4]=max(worst[4],norm(B-(coord(B,T)@U).reshape(d,d)))
        print("length",n,"degree-three dimension",len(T),"steps",3*len(G))
    print("Majorana, generator, orthogonality, path and closure errors",worst)
    assert max(worst)<1.e-11

def generate(n,G,T,F,eta,rho):
    d=len(F)
    ideal=actual=omitted=np.eye(d)
    raw=[]
    actu=[]
    count=3*len(T)
    for j in range(count):
        # Build backward, keeping left-generator suffixes.
        U=np.eye(d)
        U0=np.eye(d)
        for k in range(3):
            for m,A in enumerate(G):
                slow=(m<=1 or m>=len(G)-2)
                ang=rng.uniform(-1.,1.)*(eta if slow else .37)
                W=rotation(A,ang)
                U=W@U
                if not slow: U0=W@U0
        actual=actual@U
        ideal=ideal@U
        omitted=omitted@U0
        raw.append(coord(ideal@F@ideal.conj().T,T))
        actu.append(actual@F@actual.conj().T)
        actual=actual@rotation(F,rho*rng.uniform(-1,1))
    return ideal,actual,omitted,np.array(raw).T,np.array(actu),count

def pair_tests():
    eta=.022
    rho=1.e-10
    worst=np.zeros(9)
    for n in (2,3,4):
        Xs,Zs,C,G,T=tables(n)
        d=2**n
        D=1j*C[1]@C[-2]@C[-1]
        R=rotation(Zs[0],eta/2)
        target=Xs[0]@Xs[-1]
        c,h=np.cos(eta),np.sin(eta)
        sign=np.sign(np.trace((R@D@R.conj().T)@target).real)
        worst[0]=max(worst[0],norm(R@D@R.conj().T-c*D-sign*h*target,2))
        i1,r1,o1,A,B,k=generate(n,G,T,Zs[1],eta,rho)
        i2,r2,o2,L,M,_=generate(n,G,T,Zs[1],eta,rho)
        lam=min(svd(A,compute_uv=False)[-1],svd(L,compute_uv=False)[-1])
        u=lstsq(A,coord(D,T),rcond=None)[0].real
        v=lstsq(L,coord(i2@D@i2.conj().T,T),rcond=None)[0].real
        worst[1]=max(worst[1],max(norm(u,1),norm(v,1))*lam/sqrt(k))
        worst[2]=max(worst[2],norm((A@u)@T.reshape(len(T),-1)-D.ravel())/(norm(u,1)+1.))
        worst[3]=max(worst[3],norm(i2-r2,2)/(k*rho))
        worst[4]=max(worst[4],norm(i2-o2,2)/(12*k*eta))
        worst[5]=max(worst[5],norm(r2@R@r1-o2@o1,2)/((24*k+1)*eta+2*k*rho))
        worst[6]=max(worst[6],norm(o2@target@o2.conj().T-target,2))
        pre=np.einsum('i,ijk->jk',u,B)
        post=np.einsum('i,ijk->jk',v,M)
        err=norm(r2@R@pre@R.conj().T@r2.conj().T-c*post-sign*h*i2@target@i2.conj().T,2)
        worst[7]=max(worst[7],err/(6*(norm(u,1)+norm(v,1))*k*rho))
        final=(r2@R@pre@R.conj().T@r2.conj().T-c*post)/(h*sign)
        worst[8]=max(worst[8],norm(final-target,2)/(err/h+24*k*eta))
        print("two lists length",n,"least singular value %.6g"%lam,"coefficient sum %.6g"%
              ((norm(u,1)+norm(v,1))/h),"error before division %.6g"%err,"absolute residual %.6g"%norm((A@u)@T.reshape(len(T),-1)-D.ravel()))
        assert lam>1.e-10
    print("mixing, coefficient, backward error, probe omission, contact omission, full omission,"
          " commutation, leakage and final ratios or errors",worst)
    assert max(worst)<1.0001 and max(worst[[0,2,6]])<1.e-10

def scales():
    worst=np.zeros(8)
    for n in (2,3,4,5,8,10,15,36,121,800):
        d=comb(2*n,3)
        count=100*(n+1)**6
        assert 3*(2*n-1)<=6*n
        # Logs, normalized by T M for moment and net estimates
        x=max(400.,log(n)/.90)
        slow=12.
        fast=600*n*exp((.03-1)*x)
        moment=slow+fast+1.
        worst[0]=max(worst[0],moment/20)
        worst[1]=max(worst[1],d*1005./count/(1000./8-moment))
        worst[2]=max(worst[2],(2000.+log(count)/exp(x))/3000.)
    # Exponents for the flow change, omission, coverage and scaled derivative.
    worst[3:]=[(1.e6+4000)/2.e6,(2.e6+2)/1.e9,(.1+.8)/.95,.03/.1,(.9+.03)/1.]
    print("moment, net, synthesis, scaled cost, visibility, gap, coarea and path ratios",worst)
    assert max(worst)<1.
if __name__=="__main__":
    print("seed",seed)
    size_tests()
    pair_tests()
    scales()
