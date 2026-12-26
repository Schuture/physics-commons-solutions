"""Finite neutral boxes, arithmetic and additional-orbital checks."""
from fractions import Fraction as F
from itertools import combinations
from math import pi
import numpy as np
from graph import close

rng=np.random.default_rng(73011)

def exponents():
    h, gap, clamp = 108,8,20
    # powers in upper bounds by g^(-x), including frequency denominators
    w, dw=gap,2*gap+1
    v,dv=2*clamp-1,3*clamp-1
    e, de=1+gap+2, max(2+gap,1+dw)+2
    p, dp=2*w+v+4,max(dw+w+v,2*w+dv)+4
    assert [w,dw,v,dv,e,de,p,dp]==[8,17,39,59,11,20,59,79]
    assert h-max(1+dp,1+de+p,2+p,2*e,de+e)-2 >= 4
    assert h-(dv+dw+2+6)>=4
    assert 1+clamp-2*gap>=4
    assert F(gap,2)-F(3,2)+F(1,2)+1>=3
    assert 108-15>5 and 108/16>.5+3
    assert 100+9==108+1
    print("maximum inverse losses for epsilon, polarization:",e,de,p,dp)
    print("finite error in Hartree g^(-111) N^(-1/3), threshold power",3*(111+1))
def filling():
    for _ in range(2000):
        n=int(rng.integers(1,300))
        m=int(rng.integers(1,15))
        total=int(rng.integers(n*m**3,n*(m+1)**3))
        d=total-n*m**3
        extra=np.diff((np.arange(m**3+1)*d)//m**3)
        assert np.max(extra)<=7*n
        assert sum(extra)==d
        assert np.max(abs(np.cumsum(extra-d/m**3)))<=1+1e-9
        assert d/total<=7/m
        j=int(rng.integers(total+1))
        A=int(rng.integers(n+1))
        bins=np.full(m**3,A)
        counts=np.array([j,total-j])
        all0=np.array([A,n-A])
        surplus=m**3*all0-counts
        if max(surplus)>0:
            p=np.argmax(surplus)
            assert all0[p]>0
            nfull,w=divmod(surplus[p],all0[p])
            bins[:nfull]=p*n
            if w:
                bins[nfull]+=(2*p-1)*w
            assert np.count_nonzero(bins!=A) <= 1+m**3*abs(all0[p]-counts[p]/total*n)/all0[p]+1e-9
        deficit=j-sum(bins)
        assert 0<=deficit<=d
        assert min(bins)>=0 and max(bins)<=n
        per=(total/(n*m**3))**(1/3)
        assert 1.-1e-10<=per<=1.+1./m+1.e-10
    print("spin corrections, multielectron cells and bounded cumulative flux passed")

def augment():
    # An arbitrary two-particle fermion state on 4 orbitals, extra Slater
    # particles on the orthogonal space. Coordinate basis independent of both.
    n=7
    a=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    Q=np.linalg.qr(a)[0]
    low=np.array(list(combinations(range(4),2)))
    c=rng.normal(size=len(low))+1j*rng.normal(size=len(low))
    c/=np.linalg.norm(c)
    def moments(new):
        occ=np.array(list(combinations(range(n),2+len(new))))
        amp=np.zeros(len(occ),complex)
        for coeff,sub in zip(c,low):
            amp+=coeff*np.linalg.det(Q[occ][:,:,list(sub)+list(new)])
        close(np.sum(abs(amp)**2),1.)
        M=np.eye(n)[occ].sum(1)
        rho=M.T@(abs(amp)**2)
        return rho,M.T@np.diag(abs(amp)**2)@M-np.diag(rho)-np.outer(rho,rho)
    rho,A=moments([])
    # reduced one body matrix
    z=sum(coeff*(np.outer(Q[:,i],Q[:,j])-np.outer(Q[:,j],Q[:,i])) for coeff,(i,j) in zip(c,low))
    G=z@z.conj().T
    close(np.diag(G),rho)
    for new in [[4],[4,5],[4,5,6]]:
        r,B=moments(new)
        P=Q[:,new]@Q[:,new].conj().T
        close(r-rho,np.diag(P))
        close(B-A,-abs(P)**2-2*(P*G.conj()).real)
        for _ in range(10):
            M=rng.normal(size=(n,n))
            W=M@M.T
            assert np.sum(W*(B-A)) <= 1e-10
    print("extra Slater projectors and sign of connected Coulomb change passed")
def background():
    # Cubic intersection fraction paired with a displacement.
    for _ in range(5000):
        x=rng.normal(size=3)
        L=10**rng.uniform(-1.,4.)
        loss=1.-np.prod(np.maximum(0.,1-abs(x)/L))
        assert loss<=np.sqrt(3.)*np.linalg.norm(x)/L+1e-13
    print("background overlap bound passed")

if __name__=="__main__":
    exponents()
    filling()
    augment()
    background()
