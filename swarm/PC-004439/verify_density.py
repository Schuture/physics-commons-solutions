#!/usr/bin/env python3
"""Checks of local label entropies, changes of basis and stationary reductions."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
import numpy as np
from numpy.linalg import norm,svd
from scipy.linalg import expm
from itertools import product
from verify_hierarchy import unitary,eigen,kick,configs,tensor,Id
from verify_encoder import basis,dense
seed=443951
rng=np.random.default_rng(seed)
def vec(d):
    x=rng.normal(size=d)+1j*rng.normal(size=d)
    return x/norm(x)
def H(P,q):
    p=P[P>0]
    if q==1: return -np.dot(p,np.log(p))
    if q==np.inf: return -np.log(max(p))
    return np.log(sum(p**q))/(1-q)
def entropy():
    worst=np.zeros(9)
    for a,b,c in ((2,4,1),(3,2,2),(2,2,4),(4,8,3)):
        for it in range(20):
            # a unaffected measured labels, b touched, c unmeasured
            x=vec(a*b*c)
            M=x.reshape(a,b,c)
            U=basis(b*c)
            Y=expm(1j*(U+U.conj().T)*10.**rng.uniform(-9.,.2))
            h=norm(Y-np.eye(b*c),2)
            N=(x.reshape(a,-1)@Y.T).reshape(a,b,c)
            P=(abs(M)**2).sum(axis=2)
            Q=(abs(N)**2).sum(axis=2)
            w=P.sum(axis=1)
            worst[0]=max(worst[0],max(abs(w-Q.sum(axis=1))))
            p=P/w[:,None]
            s=Q/w[:,None]
            worst[1]=max(worst[1],np.max(np.sum(abs(p-s),axis=1))/(2*h))
            for q in [.5,.72,.98,1.,1.015,1.86,2.,3.5,20.,np.inf]:
                dif=abs(H(P.ravel(),q)-H(Q.ravel(),q))
                worst[2]=max(worst[2],dif/np.log(b))
                if q<=2.:
                    diff=abs(p**q*np.log(p)-s**q*np.log(s))
                    worst[3]=max(worst[3],np.max(diff/(64*np.maximum(1.e-20,abs(s-p))**.25)))
                    worst[4]=max(worst[4],dif/(128*b*b*h**.25))
                    if q!=1:
                        worst[5]=max(worst[5],max(abs(np.log((p**q).sum(axis=1)/(s**q).sum(axis=1))))/
                                     (abs(q-1)*128*b*b*h**.25))
                else:
                    worst[6]=max(worst[6],dif/(4*b*h))
                # norm product cost for a correction on b times c
                if q>1 and q<np.inf:
                    worst[7]=max(worst[7],np.exp((q-1)*dif/(2*q))/(1+b*h))
                if q>1 and q<np.inf:
                    worst[8]=max(worst[8],(1-1/q)*H(P.ravel(),q)/H(P.ravel(),np.inf))
    print("unchanged marginal error, conditional distances, entropy change,"
          " derivative, near and away from one, norm and endpoint ratios",worst)
    assert max(worst)<1.0001 and worst[0]<1.e-12

def selection():
    worst=np.zeros(5)
    for k in (2,3,4):
        d=2**k
        h=.22
        K=tensor([np.diag([1,np.exp(-h)]) for _ in range(k)])
        I=np.linalg.inv(K)
        P=dense(np.eye(d,dtype=complex)[0])
        for _ in range(20):
            A=basis(d)
            U=expm(.014j*(A+A.conj().T))
            w=tensor([vec(2) for i in range(k)])
            ell=norm(U-np.eye(d),2)
            f=norm(I@U@K,2)
            worst[0]=max(worst[0],f/(1+np.exp(h*k)*ell))
            worst[1]=max(worst[1],norm(P@U.conj().T@w)/(norm(K@w)*f))
            # Entropy lower and upper after vector norm truncation
            M=vec(d*d).reshape(d,d)
            s=svd(M,compute_uv=False)**2
            B=basis(d)
            proj=B[:,:d//2]@B[:,:d//2].conj().T
            worst[2]=max(worst[2],norm(proj@M)**2/(np.sqrt(d//2)*norm(s)))
            worst[3]=max(worst[3],norm(proj@M)**2/s[:d//2].sum())
            worst[4]=max(worst[4],-np.log(s[d//2])*s[d//2:].sum()/H(s,1.))
    print("weighted cylinder norm and mass, head projection ratios,"
          " entropy lower bound",worst)
    assert max(worst)<1.00000001

def stationary():
    worst=np.zeros(6)
    for n in (3,4):
        sig=configs(n)
        for rep in range(32):
            g=rng.uniform(.1,.97)
            j=rng.uniform(.07,.88,n-1)
            h=rng.uniform(-1.,1.,n)
            U=unitary(h,j,np.full(n,g))
            z,V=eigen(U)
            # Middle spin after a period on input pure there
            a=vec(2)
            b=vec(2**(n-1))
            x=np.kron(a,b).reshape([2]*n).swapaxes(0,1).ravel()
            y=(U@x).reshape([2]*n).swapaxes(0,1).reshape(2,-1)
            f=kick(g).conj().T@(y@y.conj().T)@kick(g)
            exterior=configs(n-1)
            r=np.exp(-2j*(h[1]+exterior[:,:2]@j[:2]))
            w=abs(b)**2
            Q=(a[0]*a[1].conjugate())*(w@r)
            worst[0]=max(worst[0],abs(f[0,1]-Q))
            worst[1]=max(worst[1],abs(1-abs(w@r)**2-.5*np.sum(w[:,None]*w*abs(r[:,None]-r)**2)))
            # Diagonal ensemble
            c=abs(V.conj().T@x)**2
            rho=V@np.diag(c)@V.conj().T
            worst[2]=max(worst[2],norm(U@rho@U.conj().T-rho))
            worst[3]=max(worst[3],max(abs(np.trace(rho@np.diag(s))) for s in sig.T)/np.cos(g))
            v=V.reshape([2]*n+[2**n]).swapaxes(0,1).reshape(2,-1,2**n)
            mins=[]
            for i in range(2**n):
                W=v[:,:,i]
                R=W@W.conj().T
                mins.append(np.linalg.det(R).real)
                worst[4]=max(worst[4],abs((1-np.trace(R@R))/2-np.linalg.det(R)))
            assert min(mins)>1.e-12
            worst[5]=max(worst[5],1.e-12/min(mins))
    print("stationary coherence, phase variance and invariance errors,"
          " z bound, determinant identity and small threshold ratio",worst)
    assert max(worst)<1.00001 and max(worst[[0,1,2,4]])<1.e-10

def distribution():
    worst=np.zeros(7)
    # Exact geometric lengths and limits in a sample of many draws.
    for alpha,p,T in ((.3,.4,1.e5),(.65,.7,1.e4),(.2,1.,1.e7)):
        q=p*T**(-alpha)
        L=rng.geometric(q,(100000,2))
        x=L*q
        worst[0]=max(worst[0],abs(x.sum(axis=1).mean()-2.))
        worst[1]=max(worst[1],abs(x.min(axis=1).mean()-1/(2-q)))
        for s in (.1,.6,1.,2.):
            y=int(s/q)
            worst[2]=max(worst[2],abs(np.mean(L[:,0]>y)-(1-q)**y))
            worst[3]=max(worst[3],abs(np.mean(np.min(L,axis=1)>y)-(1-q)**(2*y)))
        # overlap of the finite dependence neighborhoods
        for r in (1,3,7,11):
            n=100
            e=1-q
            cov=np.fromfunction(lambda i,j:e**(2*r+1+np.minimum(abs(i-j),2*r+1))-e**(4*r+2),(n,n))
            worst[4]=max(worst[4],np.sum(cov)/(n*(4*r+1)))
            # near heights exceptional mass
            a=alpha+(1-alpha)/5
            b=alpha+3*(1-alpha)/5
            pr=p*((T-T**b)**(-alpha)-(T+T**b)**(-alpha))
            worst[5]=max(worst[5],pr/(2*p*alpha*T**b/(T-T**b)**(alpha+1)))
            worst[6]=max(worst[6],(a+b)/(1+alpha))
    print("geometric law errors, variance, height mass and exponent ratios",worst)
    assert max(worst)<1.0001 and max(worst[:4])<.03
if __name__=="__main__":
    print("seed",seed)
    entropy()
    selection()
    stationary()
    distribution()
