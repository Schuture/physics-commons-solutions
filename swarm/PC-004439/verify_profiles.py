#!/usr/bin/env python3
"""Moments of spectral phases, traces of powers, and the profile of a commutator."""
import os
for k in ("OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
    os.environ[k]="1"
from math import factorial,pi
from itertools import permutations,product
from collections import defaultdict
import numpy as np
from numpy.linalg import svd,norm
from verify_encoder import basis
from verify_products import products,minsep
from verify_hierarchy import Z,unitary,eigen,configs
seed=443950
rng=np.random.default_rng(seed)
def random(a,b):
    M=rng.normal(size=(a,b))+1j*rng.normal(size=(a,b))
    return M/norm(M)
def trq(M,q):
    return sum(svd(M,compute_uv=False)**(2*q))
def marg(P,q):
    return max(sum(P.sum(axis=i)**q) for i in (0,1))
def entropy(P,q):
    return np.log(sum(P**q))/(1-q)
def graph():
    worst=np.zeros(7)
    for a,b in ((2,2),(2,3),(3,2)):
        for k in range(2,5):
            v=np.array(list(product(range(a*b),repeat=k)))
            L,R=v//b,v%b
            rev=np.roll(L,-1,axis=1)*b+R
            surv=np.all(np.sort(v,axis=1)==np.sort(rev,axis=1),axis=1)
            perms=list(permutations(range(k)))
            edges=np.array([np.all(v==rev[:,p],axis=1) for p in perms])
            assert np.array_equal(surv,edges.any(axis=0))
            for rep in range(16):
                M=random(a,b)*np.exp(-rng.uniform(0,7,(a,b)))
                M/=norm(M)
                P=abs(M)**2
                w=np.prod(P.ravel()[v],axis=1)
                H=marg(P,k)
                worst[0]=max(worst[0],max(edges@w)/H)
                worst[1]=max(worst[1],sum(w[surv])/(factorial(k)*H))
                worst[2]=max(worst[2],H/sum(w[surv]))
                Y=M.copy()
                Y[0,:]=0
                Q=abs(Y)**2
                w1=np.prod(Q.ravel()[v],axis=1)
                u=max(Q.sum(axis=0))
                t=max(Q.sum(axis=1))
                worst[3]=max(worst[3],max(edges@w1)/(Q.sum()*max(t,u)**(k-1)))
                # Real power interpolated between 1 and k
                q=1+rng.uniform(0,k-1)
                B=trq(Y,k)**((q-1)/(k-1))*Q.sum()**((k-q)/(k-1))
                worst[4]=max(worst[4],trq(Y,q)/B)
                worst[5]=max(worst[5],marg(Q,q)/trq(Y,q))
                # Actual geometric sum, versus the surviving terms
                z=np.exp(1j*rng.uniform(-pi,pi,a*b))
                diff=minsep(products(z,k))
                N=int(3.e3/diff)
                rat=np.prod(z[v]*z[rev].conj(),axis=1)[~surv]
                filt=(1-rat**N)/(N*(1-rat))
                coeffs=np.prod(M.ravel()[v]*M.ravel()[rev].conj(),axis=1)
                worst[6]=max(worst[6],abs(filt@coeffs[~surv])*N*diff/(2*sum(abs(coeffs))))
    print("matched graphs, factorial bound, diagonal lower bound, partial mass,"
          " interpolation, convexity and geometric ratios",worst)
    assert max(worst)<1.0000001

def slices():
    worst=np.zeros(8)
    for a,b in ((2,2),(3,5),(6,8),(12,11)):
        for rep in range(32):
            M=random(a,b)*np.exp(-rng.uniform(0,8,(a,b)))
            M/=norm(M)
            P=abs(M)**2
            u=P.sum(axis=1)
            v=P.sum(axis=0)
            x=np.floor(-np.log2(u)).astype(int)
            y=np.floor(-np.log2(v)).astype(int)
            scale=int(np.ceil(np.log2(a*b))*4)
            q=rng.uniform(1.001,4.65)
            Y=[]
            lhs=0
            for i in sorted(set(x)):
                for j in sorted(set(y)):
                    if max(i,j)>=scale: continue
                    W=M.copy()
                    W[x!=i,:]=0
                    W[:,y!=j]=0
                    Y.append(W)
                    lhs+=np.sum(abs(W)**2)*2.**(-min(i,j)*(q-1))
            err=M-sum(Y)
            worst[0]=max(worst[0],norm(err)**2/((a+b)*2.**(-scale)))
            worst[1]=max(worst[1],lhs/(2.**(q-1)*(sum(u**q)+sum(v**q))))
            Y.append(err)
            worst[2]=max(worst[2],trq(M,q)/(len(Y)**(2*q-1)*sum(trq(w,q) for w in Y)))
            # dual norm bound and ordered singular values
            A=random(a,b)
            r=2*q
            p=r/(r-1)
            worst[3]=max(worst[3],abs(np.vdot(A,M))/(trq(A,p/2)**(1/p)*trq(M,q)**(1/r)))
            U,s,V=svd(M,full_matrices=False)
            E=(U*s**(r-1))@V/trq(M,q)**(1/p)
            worst[4]=max(worst[4],abs(trq(E,p/2)-1))
            worst[5]=max(worst[5],abs(np.vdot(E,M)-trq(M,q)**(1/r)))
            # cutoff on tiny labels and probability of atypical weight
            h=entropy(u,1.03)
            s=entropy(u,.91)
            eps=.18
            worst[6]=max(worst[6],sum(u[u>np.exp(-h+eps)])*np.exp(.03*eps))
            worst[7]=max(worst[7],sum(u[u<np.exp(-s-eps)])*np.exp(.09*eps))
    print("slice cutoff and load, Schatten sum and dual bound, dual errors,"
          " large and small label weights",worst)
    assert max(worst)<1.0000001 and max(worst[[4,5]])<1.e-12

def gaussian():
    worst=np.zeros(7)
    for d in (3,5,7):
        for rep in range(3):
            V=basis(d)
            A=V@np.diag(rng.choice([-1.,1.],size=d))@V.conj().T
            if norm(A-np.eye(d))<1.e-10 or norm(A+np.eye(d))<1.e-10:
                A=V@np.diag(np.r_[1.,-np.ones(d-1)])@V.conj().T
            b=abs(A)**2*(1-np.eye(d))
            kappa=np.sum(b**2)/d
            assert max(b.sum(axis=0))<=1+1.e-12
            # Constant term of a trigonometric polynomial via exponent DP.
            def powers(k):
                out={(0,)*d:1.}
                for it in range(k):
                    new=defaultdict(float)
                    for key,y in out.items():
                        for i,j in product(range(d),repeat=2):
                            if i==j: continue
                            c=list(key)
                            c[i]+=1
                            c[j]-=1
                            new[tuple(c)]+=b[i,j]*y
                    out=new
                    yield out[(0,)*d]
            m=np.array(list(powers(5)))/d**(np.arange(1,6)/2)
            worst[0]=max(worst[0],abs(m[0])+abs(m[1]-kappa))
            worst[1]=max(worst[1],abs(m[2])*d**.5/6)
            worst[2]=max(worst[2],abs(m[3]-3*kappa**2)*d/100)
            worst[3]=max(worst[3],abs(m[4])*d**.5/500)
            worst[4]=max(worst[4],np.trace(np.linalg.matrix_power(b,4))/d)
            # Difference of fourth powers on tracial unit balls.
            R=V@A@V.conj().T
            off=lambda M:M-np.diag(M.diagonal())
            worst[5]=max(worst[5],abs(kappa-np.sum(abs(off(R))**4)/d)/(4*norm(A-R)/np.sqrt(d)))
            worst[6]=max(worst[6],np.sum((b**2).sum(axis=0)**2)/d)
    print("center and variance errors, normalized cumulant costs, graph,"
          " continuity and overlap ratios",worst)
    assert max(worst)<1.000001 and worst[0]<1.e-12
def otoc():
    worst=np.zeros(5)
    for a,b,c in ((2,2,1),(3,3,1),(2,2,4),(2,4,3)):
        for rep in range(12):
            d=a*b*c
            A=np.kron(np.kron(basis(a),np.eye(b)),np.eye(c))
            B=np.kron(np.kron(np.eye(a),basis(b)),np.eye(c))
            z=np.exp(1j*rng.uniform(-pi,pi,d))
            coeff=defaultdict(float)
            count=defaultdict(int)
            for i,j,k,l,m in product(range(a),range(a),range(b),range(b),range(c)):
                if i==j or k==l: continue
                x,y,u,v=[(o*b+p)*c+m for o,p in ((i,k),(j,k),(j,l),(i,l))]
                w=abs(A[y,x]*B[v,x])**2/d
                r=[0]*d
                for val in (x,u): r[val]+=1
                for val in (y,v): r[val]-=1
                coeff[tuple(r)]+=w
                count[tuple(r)]+=1
            e=sum(y*y for y in coeff.values())
            worst[0]=max(worst[0],max(count.values())/4.)
            worst[1]=max(worst[1],e*d/4)
            worst[2]=max(worst[2],sum(coeff.values()))
            w=(1-np.mean(abs(A.diagonal())**2))*(1-np.mean(abs(B.diagonal())**2))
            worst[3]=max(worst[3],abs(w-sum(coeff.values())))
            for t in (3,19):
                X=A*z[None,:]**t*z.conj()[:,None]**t
                pred=2*w-2*sum(y*np.prod(z**(t*np.array(p))).real for p,y in coeff.items())
                worst[4]=max(worst[4],abs(norm(X@B-B@X)**2/d-pred))
    print("rectangle multiplicity, variance and weight ratios,"
          " factorization and commutator errors",worst)
    assert max(worst)<1.000001 and max(worst[[3,4]])<1.e-10
if __name__=="__main__":
    print("seed",seed)
    graph()
    slices()
    gaussian()
    otoc()
