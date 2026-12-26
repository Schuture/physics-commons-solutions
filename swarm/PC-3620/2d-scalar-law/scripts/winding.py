"""Tests for the angular winding obstruction and smooth elimination."""
import numpy as np
from itertools import product
from scipy.linalg import eigvalsh
from scipy.spatial.distance import cdist
pi=np.pi
rng=np.random.default_rng(131205)

def phase(p):
    w=p[...,0]+1j*p[...,1]
    return w**2 / np.where(abs(w)==0.,1.,abs(w)**2) + (abs(w)==0.)
def winding(z):
    return (np.angle(np.roll(z,-1)*z.conj())/(2*pi)).sum()

def test_det():
    # Smooth covariant rank-one projection on a shifted lattice.
    # Its rank-one compression is explicit and vanishes at (.5,.5).
    modes=np.array(list(product(range(-2,3),repeat=2)))
    def det(k):
        p=k[:,None,:]+modes
        a=np.maximum(.83**2-(p*p).sum(2),0.)**3
        u=a/np.linalg.norm(a,axis=1,keepdims=True)
        return (u*u*phase(p)).sum(1)
    grid=np.linspace(0.,2*pi,240,endpoint=False)
    cs=np.array([np.cos(grid),np.sin(grid)]).T
    # shifted fundamental domain [-.25,.75]^2
    outer=.25+.5*cs/np.max(abs(cs),axis=1,keepdims=True)
    winds=[winding(det(v)) for v in [.1*cs,outer,.5+.04*cs]]
    print("rank-one test, inner, outer and compensating windings",np.round(winds,6))
    assert np.max(abs(np.array(winds)-[2.,0.,-2.]))<1.e-6
    p=.5+modes
    a=np.maximum(.83**2-(p*p).sum(1),0.)**3
    v=a/np.linalg.norm(a)
    P=np.outer(v,v)
    U=np.diag(phase(p))
    H=np.eye(len(P))-2*P
    m=np.linalg.norm(H@U-U@H,2)
    print("at the singular compression |det|, commutator, twice distance",abs(v@U@v),m,2*min(abs(eigvalsh(H))))
    assert abs(v@U@v)<1.e-12 and m>2-1e-12

def test_elimination():
    # Small finite matrices with arbitrarily small diagonal entries.
    # Include a singular D, made nonsingular by the perturbation.
    largest=np.zeros(5)
    for _ in range(50):
        n=28
        D=rng.uniform(-1.,1.,size=n)
        D[0]=0.
        D[1]=.00001
        r=.3
        b=np.minimum(np.sqrt(abs(D)),1.)
        chi=np.maximum(0.,np.minimum(2.-b/r,1.))
        S=np.divide(1-chi**2,D,out=np.zeros(n),where=D!=0)
        V=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
        V=V+V.T.conj()
        V*=.41/np.linalg.norm(V*S,np.inf)
        H=np.diag(D)+V
        A=np.linalg.solve(np.eye(n)+V*S,V)
        F=np.diag(D)+chi[:,None]*A*chi
        inv=np.linalg.inv(F)
        err=np.linalg.norm(inv-chi[:,None]*np.linalg.inv(H)*chi-np.diag(S),np.inf)/np.linalg.norm(inv,np.inf)
        hermit=np.linalg.norm(A-A.T.conj(),2)
        U=np.diag(phase(rng.normal(size=(n,2))))
        e,Q=np.linalg.eigh(F)
        P=Q[:,e<0]@Q[:,e<0].T.conj()
        den=np.linalg.norm(F@U-U@F,2)
        ratio=2*min(abs(e))*np.linalg.norm(P@U-U@P,2)/den
        rowratio=np.linalg.norm(A*chi,np.inf)*.59/np.linalg.norm(V*chi,np.inf)
        e0=min(abs(eigvalsh(H)))
        gapratio=(1./e0+1./r**2)**-1/min(abs(e))
        largest=np.maximum(largest,[err,hermit,ratio,rowratio,gapratio])
    print("largest inverse rel. error, symmetry error, three bound ratios",largest)
    assert (largest < [1.e-9,1.e-12,1.,1.,1.+1.e-9]).all()

def test_shell():
    # jittered shell with exactly one atom per angular spacing >= h
    for h in [.10,.02,.001,.0001]:
        n=2*int(pi/(1.1*h))
        ang=2*pi*np.arange(n)/n
        length=2+h*h*(rng.uniform(-1,1,size=n))
        q=length[:,None]*np.array([np.cos(ang),np.sin(ang)]).T
        r=min(128*h,.25)
        ratios=np.zeros(4)
        for t in [0.,1.,2.,3.,4.2]:
            for i in range(16):
                p=np.array([t,0.])+rng.uniform(-1.,1.,2)*rng.choice([h*h,h,.25])
                dst=p-q
                b=np.sqrt(abs((dst*dst).sum(1)-1))
                bp=min(np.sqrt(abs(p@p-1)),1)
                small=np.minimum(1.,b)
                angular=np.max(abs(phase(dst)-phase(p))/(6*(small+bp+h)))
                vals=np.geomspace(h,1,50)
                count=np.max(h*np.searchsorted(np.sort(small),vals,side='right')/(16*vals))
                high=b>=r
                neumann=(h*h/(b[high]**2)).sum()/(64*h/r)
                first=(h*h*small[high]/(b[high]**2)).sum()/(32*h*np.log2(2/r))
                ratios=np.maximum(ratios,[angular,count,neumann,first])
        print(f"h={h} max angle, mass, tail, moment ratios",ratios)
        assert ratios.max()<1.
    hs=np.geomspace(1.e-50,1./512,1000)
    r=128*hs
    chi=32*hs*r
    L=64*hs/r
    mu=32*hs*np.log2(2/r)
    C=6*chi*(4*r/(1-L)+hs/(1-L)**2+2*mu/(1-L)**2)
    ratio=C/(4.e7*hs**3*np.log2(2/hs))
    print("max analytic path/commutator constant ratio, min trivial bound",ratio.max(),2e8*(1/512)**3*np.log2(2*512))
    assert ratio.max()<1 and 2e8*(1/512)**3*np.log2(2*512)>1.

if __name__=="__main__":
    test_det()
    test_elimination()
    test_shell()
