"""Finite-dimensional counterparts of the probability and energy steps of Appendix W."""
import numpy as np
from scipy.linalg import expm
from numpy.linalg import norm
from math import pi, factorial
from itertools import product
from spin import ground, reduce, H, V, opnorm, randmat, ent
from stress import bond
from entropy_gradient import power
from local_fields import omega
from functools import lru_cache

def current_number():
    # Test the diagonal used to get the coefficient of the point density.
    for b in range(3):
        total=0.
        for a in range(3):
            for n in range(4):
                x=2*omega(((b,1),(a,-n),(a,n),(b,-1)))
                total+=x*(1 if n==0 else 2)
        assert abs(total-3)<1.e-12
    print("Point density diagonal for spin-1 current excitation",total)
    assert abs(2*pi*V*2*.75/3-pi*V)<1.e-12

def line_profile(x):
    def at(l,r):
        return np.where((l<=x)&(x<=r),(x-l)*(r-x)/(r-l),0.)
    return (at(0.,1.)-at(.5,1.)-at(0.,.25)+at(.25,.5))/2

def smearing(n,s):
    p=ground(n)[1]
    h=H(n).toarray()
    e,R=np.linalg.eigh(h)
    u=s*(e-e[0])/V
    assert abs(R[:,0]@p)>1-1.e-10
    # mass one near-neighbor average of energy bonds, centered
    f=line_profile((np.arange(s)+.5)/s)
    yh=np.zeros_like(h)
    for j,x in enumerate(f):
        for l,k in enumerate([1.,4.,6.,4.,1.]):
            a=-.5*bond(n,j+l-2).toarray()-.25*np.eye(len(p))
            yh+=x*s*(2*pi/V)*k/16*(a-np.eye(len(p))*e[0]/n)
    y=R.T@yh@R
    t,b=np.polynomial.legendre.leggauss(48)
    for d in [.08,.19,.32]:
        w=b*np.exp(-1/(1-t*t))
        w/=sum(w)
        phase=np.exp(1j*np.outer(u,t*d))
        avg=y*((phase*w)@phase.conj().T)
        assert norm(avg-avg.conj().T)<1.e-8
        avg=avg.real
        assert norm(avg[:,0])<=norm(y[:,0])+1.e-9
        mu,U=np.linalg.eigh(avg)
        ratios=[]
        for K in (1.,2.,4.):
            z=(U*mu.clip(-K,K))@U.T
            ratios.append(K*norm((z-avg)[:,0])/norm(avg@avg[:,0]))
        assert max(ratios)<1+1.e-10
        print("n=%d delta=%.2f   norm=%.6g  fourth root=%.6g   max clip ratio=%.6g"%(
            n,d,norm(avg[:,0]),np.sqrt(norm(avg@avg[:,0])),max(ratios)))

def probabilities(n,rng):
    v=ground(n)[1]
    m=n//2
    d=2**m
    R=reduce(v,n,range(m))
    a=-power(R)-np.eye(d)*ent(R)
    b=randmat(rng,d,d)
    b=b+b.conj().T
    b=b/opnorm(b)-np.eye(d)*np.trace(R@b).real/opnorm(b)
    left=lambda x:(x@v.reshape(d,d)).ravel()
    maxr=0.
    for t in [.1,.6,2.3,3.1]:
        p=expm(1j*t*a)
        z=expm(1j*t*b)
        ar=-power(reduce(v,n,range(m,n)))-np.eye(d)*ent(R)
        assert norm(left(p)-(v.reshape(d,d)@expm(1j*t*ar).T).ravel())<1.e-9
        maxr=max(maxr,norm(left(p-z))/(abs(t)*norm(left(a-b))))
    assert maxr<=1+1.e-10
    w=np.linalg.eigvalsh(R)[::-1]
    w=w[w>1.e-14]
    x=-np.log(w)
    for k in range(1,len(w)+1):
        for l in (.2,1.,2.):
            z=w[:k].sum()
            assert w[x<=np.log(k)].sum()<=z+1.e-10
            assert z<=w[x<=np.log(k)+l].sum()+np.exp(-l)+1.e-10
    print("N=%d maximum Duhamel ratio %.7f  ranks for weight .7, .9, .99"%(
        n,maxr),np.searchsorted(np.cumsum(w),[.7,.9,.99])+1)

def ordered(rng):
    # A two-dimer state with commuting, independent groups and
    # incompatible observables within each group
    u=np.kron([1,0,0,-1],[0,1,1,0])/2.
    ops=[]
    for l in range(2):
        for j in range(3):
            a=randmat(rng,4,4)
            a=a+a.conj().T
            a/=opnorm(a)
            b=np.kron(*((a,np.eye(4)) if l==0 else (np.eye(4),a)))
            ops.append(b-np.eye(16)*np.vdot(u,b@u).real)
    @lru_cache(None)
    def partitions(w):
        if not w: return ((),)
        i=w[0]
        P=[]
        for p in partitions(w[1:]):
            P.append(((i,),)+p)
            for j in range(len(p)):
                P.append(p[:j]+((i,)+p[j],)+p[j+1:])
        return tuple(P)
    @lru_cache(None)
    def moment(w):
        v=u
        for j in w[::-1]: v=ops[j]@v
        return np.vdot(u,v)
    def cum(w):
        return sum((-1)**(len(p)-1)*factorial(len(p)-1)*np.prod([moment(g) for g in p])
                   for p in partitions(w))
    mx=0.
    for l in [2,3,4]:
        c=0.
        for w in product(range(6),repeat=l):
            z=cum(w)
            if min(w)<3<=max(w): mx=max(mx,abs(z))
            c+=z
        T=sum(ops)
        total=np.vdot(u,np.linalg.matrix_power(T,l)@u)
        if l==4: total-=3*norm(T@u)**4
        assert abs(c-total)<1.e-9
    assert mx<1.e-10
    print("Largest absolute mixed ordered cumulant", mx)

if __name__=="__main__":
    rng=np.random.default_rng(101678)
    current_number()
    smearing(8,4)
    for n in (6,8,10,12,14):
        probabilities(n,rng)
    ordered(rng)
    print("PASS")

