#!/usr/bin/env python3
"""Numerical tests for the synchronous C-infinity pulse train.
Test angles and trial counts are chosen for small matrices, not as an
estimate of the asymptotic onset. Some other constants use log units.
"""
import os
for name in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[name]="1"
from math import exp,log,sqrt,pi,comb
from itertools import combinations,product
import numpy as np
from numpy.linalg import norm,svd,lstsq
from scipy.linalg import expm
from verify_tangents import X,Y,Z,Id,strings,local,tensor
from verify_channels import rotation,tables
from verify_encoder import basis
from verify_hierarchy import configs
from verify_response import response
seed=443934
rng=np.random.default_rng(seed)
def smooth():
    z=(np.arange(100001)+.5)/100001
    f=np.exp(-1/(z*(1-z)))
    f=f/np.mean(f)
    ratios=[np.max(f)/10.]
    print("bump maximum",np.max(f))
    # log of the duration, including all layers and all repetitions
    # with an M^-2 budget, and the decay in every fixed derivative.
    maxlog=-1.e100
    T=200
    for M in [10**i for i in range(3,41)]:
        Q=int(np.ceil(M**.41))
        L=int(np.ceil(M**.88))
        dF=log(2.e4)+Q*log(16)+log(1+200*Q)-20*T*Q
        dG=log(1+2*100*(L+1)**6*(1+20*L))-20*T*M**.02
        maxlog=max(maxlog,42*log(M)+np.logaddexp(dF,dG))
        for k in range(5):
            ratios.append((k+1)*20*Q/(100*Q**1.04))
            ratios.append((k+1)*20*M**.02/(100*M**.04))
    print("largest log duration with M^2 weight, max bump/derivative ratio",maxlog,max(ratios))
    assert maxlog<-1 and max(ratios)<1

def padded():
    worst=np.zeros(4)
    for n in (2,3,4,5):
        h=rng.uniform(-pi,pi,n)
        bonds=rng.uniform(-pi,pi,n-1)
        ops=[(x,x+1,X if j==0 else Z,rng.uniform(.01,.07))
                for j in range(2) for x in range(n)]
        for x in range(n-1):
            ops.extend([(x,x+2,W,rng.uniform(.01,.07)) for W in (np.kron(X,Y),np.kron(Z,Z))])
        # overlapping noncommuting sequence, including one observed generator
        ops+=ops[1:n+1]
        for a in range(n):
            for b in range(a+1,n+1):
                m=b-a
                L=a+int(a>0)
                R=b-int(b<n)
                if R<=L: continue
                reduced=[]
                for x,y,P,w in ops:
                    pad=max(0,x-1)>=a and min(n,y+1)<=b
                    assert pad==(x>=L and y<=R)
                    if pad: reduced.append((x,y,P,w))
                def system(l,r,hh):
                    tags=configs(r-l)
                    v=tags@hh+(tags[:,1:]*tags[:,:-1])@bonds[l:r-1]
                    U=np.diag(np.exp(-1j*v))
                    A=None
                    for j,(x,y,P,w) in enumerate(reduced):
                        op=local(r-l,x-l,y-l,P)
                        S=expm(-1j*w*op)
                        U=S@U
                        if j==len(reduced)//2: A=w*op
                        if A is not None: A=S@A@S.conj().T
                    return U,A
                U,A=system(a,b,h[a:b])
                labels=configs(m)
                for z in product((-1,1),repeat=L-a+b-R):
                    hh=h[L:R].copy()
                    mask=np.ones(2**m,bool)
                    phase=0.
                    if a<L:
                        hh[0]+=bonds[a]*z[0]
                        phase+=h[a]*z[0]
                        mask&=labels[:,0]==z[0]
                    if R<b:
                        hh[-1]+=bonds[R-1]*z[-1]
                        phase+=h[b-1]*z[-1]
                        mask&=labels[:,-1]==z[-1]
                    v,C=system(L,R,hh)
                    u=U[mask][:,mask]
                    worst[0]=max(worst[0],norm(u-np.exp(-1j*phase)*v,2))
                    worst[1]=max(worst[1],norm(A[mask][:,mask]-C,2))
                    worst[2]=max(worst[2],norm(U[mask][:,~mask]))
                    worst[3]=max(worst[3],norm(u.conj().T@A[mask][:,mask]@u-v.conj().T@C@v))
    print("padded pulse sector error, generator error, leakage, right-generator error",worst)
    assert max(worst)<1.e-10

def pauli_path(q):
    # all strings reached by quarter rotations, one per whole layer pair
    ps=strings(q)
    xs,zs,c,G,V=tables(q)
    gates=xs+zs+[x@y for x,y in zip(zs[1:],zs)]
    points={3*4**(q-1):[]}
    scan=list(points)
    for origin in scan:
        P=ps[origin]
        for j,A in enumerate(gates):
            if norm(P@A-A@P)<1.e-12: continue
            U=rotation(A,pi/4)
            T=U@P@U.conj().T
            k=next(k for k,R in enumerate(ps) if abs(np.vdot(R,T))>.99*(2**q))
            if k not in points:
                points[k]=points[origin]+[j]
                scan.append(k)
    assert len(points)==4**q-1
    assert max(map(len,points.values()))<=15*q
    return gates,points,zs[0],ps

def sparse_trials():
    worst=np.zeros(5)
    for q in (2,3):
        gates,paths,A,ps=pauli_path(q)
        for k,path in paths.items():
            W=A
            total=0.
            for idx in path:
                for j,P in enumerate(gates):
                    v=pi/4 if j==idx else rng.uniform(.0001,.0002)
                    if j!=idx: total+=v
                    T=rotation(P,v)
                    W=T@W@T.conj().T
            err=min(norm(W-r*ps[k],2) for r in (-1,1))
            worst[0]=max(worst[0],err/(2*total+1.e-12))
            worst[1]=max(worst[1],abs(np.vdot(ps[k],W)/(2**q)-np.sign(np.vdot(ps[k],W).real)))
        print("F sites",q,"axes",len(paths),"longest single-selection path",max(map(len,paths.values())))
    for l in (2,3,4):
        xs,zs,c,G,D=tables(l)
        for k,t in enumerate(combinations(range(2*l),3)):
            seq=[j for a,b in zip((2,1,0),reversed(t)) for j in range(a,b)]
            slow=sum(j in {1,2*l-3} for j in seq)
            worst[2]=max(worst[2],slow/6)
            assert len(seq)<10*l
            W=zs[1]
            total=0.
            for idx in seq:
                for j in list(range(0,len(G),2))+list(range(1,len(G),2)):
                    v=pi/4 if j==idx else rng.uniform(1.e-6,2.e-6)
                    if j!=idx: total+=v
                    T=rotation(G[j],v)
                    W=T@W@T.conj().T
            err=min(norm(W-r*D[k],2) for r in (-1,1))
            worst[3]=max(worst[3],err/(2*total+1.e-12))
            worst[4]=max(worst[4],err*2*sqrt(len(D)))
    print("unused rotations, F pairing error, slow swap count, G unused terms and margin",worst)
    assert max(worst)<1.00001

def omission():
    # Physical crossing after a full differential. A small toy F list.
    worst=np.zeros(8)
    n=4
    P=strings(2)[1:]
    emb=lambda x: np.kron(np.eye(2),np.kron(x,np.eye(2)))
    j=8.e-9
    bdy=local(4,0,2,np.kron(Z,Z))
    W0=basis(4)
    P0=np.array(P)
    for trial in range(8):
        M=np.eye(4)
        V=np.eye(16)
        vals=[]
        actual=[]
        total=0
        for k in range(48):
            rot=basis(4)
            M=M@rot
            V=V@emb(rot)
            angle=rng.uniform(0.,j)
            total+=angle
            V=V@rotation(bdy,angle)
            A=np.kron(Z,Id)
            vals.append(M@A@M.conj().T)
            actual.append(V@emb(A)@V.conj().T)
        m=np.array(vals)
        C=P0.reshape(15,-1).conj()@m.reshape(48,-1).T/4
        s=svd(C,compute_uv=False)[-1]
        a=rng.normal(size=15)
        a=a/norm(a)
        v=lstsq(C,a,rcond=None)[0].real
        target=emb(np.einsum('i,ijk->jk',a,P0))
        rep=np.einsum('i,ijk->jk',v,actual)
        worst[0]=max(worst[0],norm(v,1)*s/sqrt(48))
        worst[1]=max(worst[1],norm(rep-target,2)/(2*total*norm(v,1)))
        O=basis(16)
        z=np.linalg.eigvals(O)
        xi=min(abs(x-y) for i,x in enumerate(z) for y in z[:i])
        err=norm(response(O,rep,bdy)-response(O,target,bdy),2)
        worst[2]=max(worst[2],err*xi/(16*16*norm(rep-target,2)))
        # The omitted middle may act nontrivially on both blocks.
        R=rotation(P[4],rng.uniform(-.25,.25))
        left,right=basis(4),basis(4)
        newleft=left@R
        newright=W0.conj().T@R.conj().T@W0@right
        worst[3]=max(worst[3],norm(newleft@W0@newright-left@W0@right,2))
        # F freedom through a common unitary on the minus list
        target=np.array([np.vdot(p,W0.conj().T@P[4]@W0).real/4 for p in P])
        v=lstsq(C,target,rcond=None)[0].real
        test=W0@np.einsum('i,ijk->jk',v,m)@W0.conj().T
        worst[4]=max(worst[4],norm(test-P[4],2))
        # deletion of slow contacts and invariance of X_a X_b
        xs,zs,c,G,T=tables(n)
        U=H=np.eye(16)
        total=0.
        for _ in range(5):
            for pos,A in enumerate(G):
                if pos in (1,2*n-3):
                    angle=rng.uniform(.00001,.00002)
                    total+=angle
                    U=U@rotation(A,angle)
                else:
                    R=rotation(A,rng.uniform(.3,.7))
                    U=U@R
                    H=H@R
        target=xs[0]@xs[-1]
        worst[5]=max(worst[5],norm(U-H,2)/total)
        worst[6]=max(worst[6],norm(U@target@U.conj().T-target,2)/(2*total))
        worst[7]=max(worst[7],norm(H@target-target@H))
    print("synthesis, crossing and response ratios, omitted product and lift errors,"
          " boundary and X-transport ratios, commutator",worst)
    assert max(worst)<1.00001 and max(worst[[3,4,7]])<1.e-10

def small_drift():
    worst=np.zeros(5)
    for q in (2,3,4):
        xs,zs,c,G,T=tables(q)
        Z0=zs[0]
        D=basis(2**q)
        # exact unitary products for an insertion, propagated one step at a time
        P=[(A,rng.uniform(-.0001,.0001)) for A in G]
        V=np.eye(2**q)
        for A,s in P: V=rotation(A,s)@V
        dist=sum(abs(s) for A,s in P)
        worst[0]=max(worst[0],norm(V-np.eye(2**q),2)/dist)
        a=b=Z0
        sa=sb=np.zeros_like(a)
        for n in range(1,11):
            sa=sa+a
            sb=sb+b
            worst[1]=max(worst[1],norm(sa-sb,2)/(n*n*dist))
            a=D.conj().T@a@D
            b=(V@D).conj().T@b@(V@D)
            worst[2]=max(worst[2],norm(a-b,2)/(2*n*dist))
    for T in (100.,1000.,1.e4):
        r=T/10
        dlog=(2*r+1)*log(2.)
        gap=3*T+log(2000.)
        worst[3]=max(worst[3],(gap*1.02+dlog)/(6*T))
        worst[4]=max(worst[4],(gap*1.02+gap*8/3)/(30*T))
    print("insertions, averaged and instantaneous ratios, short-box rate and drift margins",worst)
    assert max(worst)<1.000001

def estimates():
    worst=np.zeros(10)
    for M in [10,100,1000,10000,1.e6,1.e14]:
        Q=int(np.ceil(M**.41)); L=int(np.ceil(M**.88))
        # worst probability for up to 11 rare specified marks
        p=.5/M**2
        logP=11*log(p)+(4*Q+4*L+20)*np.log1p(-4/M**2)
        if M>=100:
            worst[0]=max(worst[0],-logP/(24*log(M)))
            assert logP+40*log(M)>=16*log(M)
        worst[1]=max(worst[1],log(1+4*exp(-10.))/(10*10000))
        worst[2]=max(worst[2],(2*Q**1.04*log(16)+log(1+L))/M/1.e6)
    for x in [400.,800.,1600.,1.e4]:
        # x=log M, use ratios to avoid underflow for large T
        worst[3]=max(worst[3],6./20+600*2*exp((.88+.04-1)*x)/20)
        worst[4]=max(worst[4],.41*2.04/.86)
        worst[5]=max(worst[5],.41*2.04/.93)
        worst[6]=max(worst[6],1/(3*.36*.99))
        worst[7]=max(worst[7],.86/.88)
        worst[8]=max(worst[8],.40/.41)
        worst[9]=max(worst[9],.93/1)
    print("mask probability, net, boundary deletion, path, two differential costs,"
          " disjoint intervals, distance, Q and response ratios",worst)
    assert max(worst)<1.
if __name__=="__main__":
    print("seed",seed)
    smooth()
    padded()
    sparse_trials()
    omission()
    small_drift()
    estimates()
