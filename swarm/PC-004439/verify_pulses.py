#!/usr/bin/env python3
"""Numerical checks of extension to time dependent, finite-range pulse layers."""
import os
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"
import numpy as np
from math import pi,exp,log
from scipy.linalg import expm
from numpy.linalg import norm,det,solve
from verify_hierarchy import tensor,configs,discr

seed=443922
rng=np.random.default_rng(seed)
def local(n,i,j,O):
    return np.kron(np.eye(2**i),np.kron(O,np.eye(2**(n-j))))
def rand_her(d):
    a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    a=a+a.conj().T
    return a/norm(a,2)
def cost(A):
    return max(np.max(abs(A).sum(axis=i)) for i in (0,1))
def ldu(A):
    U=A.copy()
    L=np.eye(len(A),dtype=complex)
    for i in range(len(A)):
        L[i+1:,i]=U[i+1:,i]/U[i,i]
        U[i+1:,:]-=L[i+1:,i,None]*U[i,:]
    D=np.diag(U).copy()
    return L,D,U/D[:,None]
def spin(n):
    return [expm(-.42j*rand_her(2)) for _ in range(n)]
def pulse(n,r,h):
    A=[]
    w=0.
    for length in range(1,r+1):
        for i in range(n-length+1):
            w+=1
            A.append((i,i+length,rand_her(2**length)))
    maxm=max(sum(i<=x<j for i,j,_ in A) for x in range(n))
    return [(i,j,-1j*h*a/maxm) for i,j,a in A]
def gen(n,A):
    return sum(local(n,i,j,a) for i,j,a in A)
def ldu_check():
    worst=np.zeros(9)
    for n in (2,3,4,5):
        r=min(n,3)
        for _ in range(4):
            ps=spin(n)
            k=tensor(ps)
            left0=[ldu(P)[0] for P in ps]
            c=min(min(abs(P.diagonal())) for P in ps)
            h=1./(40*r)
            h0=h/(2**(r/2)*(1+1/c)**(2*r))
            p,q=pulse(n,r,h0),pulse(n,r,h0)
            for i,j,a in p+q:
                b=local(n,i,j,a)
                worst[0]=max(worst[0],cost(np.tril(b,-1)-local(n,i,j,np.tril(a,-1))))
                l=tensor(left0[i:j])
                y=solve(l,a@l)
                worst[1]=max(worst[1],cost(y)/(2**(r/2)*(1+1/c)**(2*r)*norm(a,2)))
                for ii,jj,aa in p:
                    bb=local(n,ii,jj,aa)
                    worst[2]=max(worst[2],cost(b@bb-bb@b)/(2*cost(b)*cost(bb)))
            G,H=gen(n,p),gen(n,q)
            L0,D0,U0=ldu(k)
            worst[3]=max(worst[3],cost(L0-tensor(left0)))
            t=.61
            K=expm(t*H)@expm((1-t)*G)@k
            L,D,U=ldu(K)
            worst[4]=max(worst[4],cost(K-L@np.diag(D)@U))
            A=solve(L,H@L)
            # directional derivative with respect to the last duration
            lead=[]
            dt=.0004
            for v in (-dt,dt):
                L1,D1,U1=ldu(expm(v*H)@K)
                lead.append((L1,D1,U1))
            dL,dD,dU=[(lead[1][j]-lead[0][j])/(2*dt) for j in range(3)]
            worst[5]=max(worst[5],cost(dL-L@np.tril(A,-1)),
                         np.max(abs(dD-A.diagonal()*D)),
                         cost(dU-(np.triu(A,1)/D[:,None]*D[None,:])@U))
            worst[6]=max(worst[6],cost(A)/(2*n*h))
            worst[7]=max(worst[7],np.max(abs(np.log(abs(D/D0))))/(2*n*h))
            for i in range(1,len(D)+1):
                worst[8]=max(worst[8],abs(det(K[:i,:i])-np.prod(D[:i])))
                assert abs(det(K[:i,:i]))>(c*exp(-2*h))**(n*i)
            # Leading Fourier coefficient from a pulse with no site factorization
            if n==2:
                d=np.exp(1j*rng.normal(size=4))
                f=np.array([2.,1.])
                w=configs(n)@f
                j0=2*np.sum(np.cumsum(w)[:-1])
                z=np.arange(199)*2*pi/199
                found=np.mean([discr(np.linalg.eigvals(K*d*np.exp(1j*v*w)))*np.exp(-1j*v*j0) for v in z])
                expected=np.prod(np.cumprod(d*D)[:-1]**2)
                assert abs(expected-found)<1e-10
    print("max triangular leakage, transformed input ratio, commutator ratio,"
          " product L, factorization, flow error, generator and pivot log ratios, minor error",worst)
    assert max(worst[[0,3,4,5,8]])<1.e-9 and max(worst)<1.
def homogeneous():
    # Autonomous generator gives exact coefficients of the series in s
    # from the quadratic recursion. Keep full support assignments.
    n,r=4,2
    h=1./(34*r)
    P=pulse(n,r,h/(2**(r/2)))
    B={(i,j):local(n,i,j,a) for i,j,a in P}
    def per_site(A):
        return max(sum(cost(a) for (i,j),a in A.items() if i<=x<j)
                   for x in range(n))
    y=[{},B]
    A=sum(B.values())
    maj=[0,1]
    ratios=[]
    for m in range(2,10):
        C={}
        for l in range(1,m):
            for (i,j),a in y[l].items():
                for (s,t),b in y[m-l].items():
                    if t<=i or j<=s:
                        continue
                    f=(min(s,i),max(j,t))
                    z=np.tril(b,-1)
                    C[f]=C.get(f,0.)+(a@z-z@a)/(m-1)
        u=2*m*r*sum(maj[l]*maj[m-l] for l in range(1,m))/(m-1)
        maj.append(u)
        y.append(C)
        ratios.append([per_site(C)/(u*h**m),u/(16*r)**(m-1)])
    L,_,_=ldu(expm(A))
    err=cost(solve(L,A@L)-sum(sum(x.values()) for x in y[1:]))
    print("series max coefficient and Catalan ratios",np.max(ratios,axis=0),"sum error %.2g"%err)
    assert np.max(ratios)<1. and err<1.e-12
def dyn():
    n,r=6,2
    worst=np.zeros(4)
    for h in (.04,.006,.0002):
        p,q=pulse(n,r,h),pulse(n,r,h)
        m=n//2
        def layer(s):
            return [.4*gen(n,s[0]),.6*gen(n,s[1])]
        P=layer([p,q])
        def dec(s):
            return [(i,j,a) for i,j,a in s if j<=m or i>=m]
        Q=layer([dec(p),dec(q)])
        U=expm(P[1])@expm(P[0])
        V=expm(Q[1])@expm(Q[0])
        B=sum(norm(a-b,2) for a,b in zip(P,Q))
        worst[0]=max(worst[0],norm(U-V,2)/B)
        z=local(n,0,1,rand_her(2))
        err=norm(U.conj().T@z@U-V.conj().T@z@V,2)
        # Omitted term first three bonds away from the original spin
        worst[1]=max(worst[1],err/(2*B*(4*r*h)**((m-1)//r)))
        A=Q[0]
        y=local(n,m-1,m+1,rand_her(4))
        exact=expm(-A)@y@expm(A)
        u=y
        v=y.copy()
        for j in range(1,6):
            u=(u@A-A@u)/j
            v=v+u
            base=2*r*.4*h
            worst[2]=max(worst[2],norm(u,2)/base**j)
            worst[3]=max(worst[3],norm(v-exact,2)/(2*base**(j+1)+2.e-13))
    print("max pulse cut, propagation, commutator and tail ratios",worst)
    assert max(worst)<1.001
def powers():
    ratios=[]
    for r in range(1,40):
        m0=3*r-2
        a=1./(128*m0)
        c=1./(8*m0)
        ratios.append([9*a/c,2**(2+.25)/8,(5./8.)/(1-a-.25-c*m0+c)])
    print("finite range decay, summability, initial cost ratios",np.max(ratios,axis=0))
    assert np.max(ratios)<1.
    # Independent every d edges, probability exponent >6 at marginal tail
    for d in (1,3,10):
        for A in (100.,3000.):
            for k in (30,60,130):
                R=2**k
                y=2*A*R
                p=100*A*d*log(log(y))/y
                assert 0<p<1 and (R/(3*d))*p>6*log(1+k)
                assert log(R)+R*log(2)-A*R/4< -A*R/5
    print("marginal tails, pulse joins and dyadic powers pass")
if __name__=="__main__":
    print("seed",seed)
    ldu_check()
    homogeneous()
    dyn()
    powers()
