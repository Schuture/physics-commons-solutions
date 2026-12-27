"""Checks for the reciprocal Fourier mass bound on unequal arcs.
No floating point run serves as proof.
"""
import math
import numpy as np
import scipy.linalg as la
from strip_assembly import test,equal,stats,random_hermitian
rng=np.random.default_rng(1294770)
alpha=1/64

def ranks():
    cases=0
    for j in range(400):
        n=int(rng.integers(8,60))
        t=10**rng.uniform(-9,-1)
        d=rng.uniform(-3,3,n)*t
        d[::3]=rng.uniform(-1,1,len(d[::3]))
        D=t+np.abs(d)
        F=(D/t)**alpha
        mode=rng.normal(size=n)+1j*rng.normal(size=n)
        V=t*random_hermitian(n)*.2
        if j%2 or j%3:
            V+=2*t*np.outer(mode,mode.conj())
        if j%3==0:
            C=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            V=V+.01*np.outer(np.sqrt(D),np.sqrt(D))*(C+C.conj().T)
        K=V/np.sqrt(np.outer(D,D))
        enhanced=F[:,None]*K/F[None,:]
        p=la.svdvals(K)
        _,s,X=la.svd(enhanced)
        Z=X[s>1/8]
        u,B=la.eigh(np.diag(d)+V)
        P=B[:,abs(u)<4*t]
        m=(abs(d)<t).sum()
        Y=P@la.null_space(Z@((np.sqrt(D)*F)[:,None]*P))
        test("dimension after unequal weights",m,Y.shape[1]+(p>1/8).sum()+(s>1/8).sum())
        if Y.shape[1]:
            cases+=1
            test("stronger energy on vectors",la.norm((np.sqrt(D)*F)[:,None]*Y,2),6*math.sqrt(t))
            test("stronger projection order",np.max(la.eigvalsh(Y@Y.conj().T-36*t*np.diag(1/D/F**2))),0)
            test("decay of forcing weight",max(F/np.sqrt(D))*math.sqrt(t),1)
        # On the right singular complement of the transformed kernel.
        X=X[s<=1/8].conj().T
        if X.shape[1]:test("tilted right singular bound",la.norm(enhanced@X,2),1/8)
    print("Nonempty intersections",cases)

def uneven():
    for rep in range(40):
        n=40
        # disjoint intervals of widely varying lengths
        R=10**rng.uniform(-6,0,n)
        R*=.18/R.sum()
        i=np.arange(n)
        x=-.21+np.cumsum(2*R)-R+.0007*i
        r=R/4
        while r.max()>.01: r/=2;R/=2
        z=np.r_[rng.uniform(-.27,.27,401), x, x+r, x+R]
        keep=abs(z[:,None]-x)<=2*r
        test("input is unique",max(keep.sum(axis=1)),1.)
        test("enlarged interval overlap",max((abs(z[:,None]-x)<=R).sum(axis=1)),2.)
        for l in [.0000001,.0001,.015,.5]:
            U=abs(z[:,None]-x)
            exit=np.maximum(0,np.minimum(2*r,U+l)-np.maximum(r,U-l))/r
            test("sum of weighted exit probabilities",max(exit@r),2*l)
            test("collars for unequal intervals",max(np.sum(exit,axis=1)),2*l/r.min())
        # The maximal cover implication from a good/bad splitting.
        masses=rng.uniform(.1,1,n)*R
        nrm=np.sum(R*R/masses)
        for y in [.2,.6,.9]:
            bad=masses<=R*y
            test("bad density at selected radii",np.sum(R[bad]),y*nrm)
    print("Unequal interval tests passed.")

def sums():
    j=np.arange(0,800,dtype=float)
    test("extra exponent sum",np.sum(2**(-2*alpha*j)),64)
    test("tilted rectangle sum",np.sum(2*(2*j+1)*2**(-15*j/32)),128)
    for m in [10,50,200,1.e3,1.e4,1.e5,1.e7]:
        for k in [m/3,m,2*m,5*m]:
            test("collar time logarithm",-22-k/12+math.log2(3+k),0)
            test("absorbing high rectangles",1.5*math.log2(1+m)-m/32,20)
    for m in [540,700,1900,2000,20000,1.e6]:
        for l in [0,m/12,m/6-90]:
            lt=-14-l-4*m/3
            test("high weighted cutoff",1-m-(.5+alpha)*lt,-10)
            test("window start versus epsilon squared",-2*m,lt)
            test("lower time hypothesis",-1.5*m,lt)
            J=max(0,math.floor(-m-2-lt))
            # Sum after extracting the first power. Multiplicities within
            # a dyadic row only grow linearly with the row number.
            tail=math.log2(sum(2*(2*(J+j)+1)*2**(-15*j/32)))-15*J/32
            test("full short-time spread",tail+m/8+.5*math.log2(m+1),32)
    for n in [20,60,200]:
        mass=rng.random(n);mass/=mass.sum()
        a=rng.random(n);a/=la.norm(a)
        R=mass+a*np.sqrt(mass)
        test("good reciprocal sum",sum(R*R/mass),4.)
    print("Threshold powers and weighted sums passed.")
if __name__=="__main__":
    ranks(); uneven(); sums()
    for k,(n,y) in sorted(stats.items()):
        print("%-42s %7d tests, maximum ratio %.6g"%(k,n,y))
    print("PASS")
