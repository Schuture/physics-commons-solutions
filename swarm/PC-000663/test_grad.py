"""Single-site magnetic tests, slicing, radial and phase checks."""
import numpy as np
import sympy as sp
from scipy.linalg import eigh, expm
from itertools import combinations
from test_chain import norm,spins,hamiltonian

def spectrum(t,X):
    h=2.*np.array(t)
    n=len(t)
    H,_,flips=hamiltonian(h)
    s=spins(n)
    B=np.array([np.diag(s[:,i]*s[:,i+1]/4.)+f for i,f in enumerate(flips)])
    A=H+np.tensordot(X-1.,B,axes=(0,0))
    E,U=eigh(A)
    G=(U*U).T@s
    J=np.stack([np.diag(U.T@b@U) for b in B],axis=1)
    return A,E,G,J

def test():
    rng=np.random.default_rng(4321)
    for n in range(2,7):
        t=rng.uniform(.25,.75,n)
        xi=rng.uniform(.05,.1,n-1)
        H,E,G,J=spectrum(t,xi)
        assert max(abs(E-G@t-J@xi))<1.e-11
        w=1.-rng.uniform(0,.1)
        assert np.max(abs(spectrum(t*w,xi*w)[1]-w*E))<1.e-11
        i=rng.integers(n)
        step=min(1.e-6,.0001*np.min(np.diff(E)))
        shift=np.eye(n)[i]*step
        deriv=(spectrum(t+shift,xi)[1]-spectrum(t-shift,xi)[1])/(2*step)
        assert max(abs(deriv-G[:,i]))<2.e-5
        charge=G.sum(axis=1).round()
        best=2.
        for a,b in combinations(range(2**n),2):
            d=max(abs(G[a]-G[b]))
            if charge[a]!=charge[b]: assert d>=2./n-1.e-8
            best=min(best,d)
        print("n",n,"min local difference %.8g min gap %.8g"%(best,np.min(np.diff(E))))
    # A flat transition at a positive gap.
    _,E,G,_=spectrum([.41,.41],np.array([.1]))
    match=min((max(abs(G[i]-G[j])),E[j]-E[i]) for i,j in combinations(range(4),2))
    assert match[0]<1.e-12 and abs(match[1]-.1)<1.e-12
    print("flat doublet with gap",format(match[1],".8g"))

def slice_test():
    x,y=sp.symbols('x y')
    A=sp.Matrix([[x,sp.Rational(1,10)],[sp.Rational(1,10),-x]])
    H=sp.diag(A,x+1)
    F=(sp.kronecker_product(H,sp.eye(3))-sp.kronecker_product(sp.eye(3),H)-y*sp.eye(9)).det()
    p=sp.Poly(F,x)
    assert 0<p.degree()<=9
    xx=np.linspace(-2.,2.,120001)
    lam=np.sqrt(xx*xx+.01)
    E=np.array([-lam,lam,xx+1.]).T
    D=np.array([-xx/lam,xx/lam,np.ones(len(xx))]).T
    eps=.437
    for z in [.001,.05,.1,.25]:
        visible=0.
        for a in range(3):
            for b in range(3):
                if a==b: continue
                visible+=np.mean((abs(E[:,a]-E[:,b])<=z)&(abs(D[:,a]-D[:,b])>=eps))*4.
        assert visible<=2.*z*p.degree()/eps+1.e-5
    for offset in [.26,.8,.95]:
        count=0
        for a in range(3):
            for b in range(3):
                gap=E[:,a]-E[:,b]-offset
                count+=np.sum(gap[:-1]*gap[1:]<0)
        assert count<=sp.Poly(F.subs(y,offset),x).degree()
    print("affine-family counting and section bound passed, degree",p.degree())

def gauge():
    rng=np.random.default_rng(37839)
    def herm():
        Q=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8))
        return (Q+Q.conj().T)/11.
    def adj(X):return X.conj().T
    A=herm()
    # Initial basis, changed by arbitrary phases; following rotation generated
    # by a covariant matrix and one enclosing eigenbasis change.
    U=expm(1j*herm())
    J=herm(); P=np.diag(np.exp(1j*rng.uniform(-3,3,8)))
    omitted=herm()*1.e-5
    current=U@expm(1j*J)
    alternative=U@P@expm(1j*adj(P)@J@P)
    assert norm(alternative-current@P)<1.e-11
    eq=current@omitted@adj(current)
    assert norm(alternative@adj(P)@omitted@P@adj(alternative)-eq)<1.e-11
    _,W=eigh(A); _,V=eigh(adj(P)@A@P)
    C=adj(W)@P@V
    assert norm(C-np.diag(np.diag(C)))<1.e-11
    assert norm(current@W@C-alternative@V)<1.e-11
    for j in range(6):
        mats=[(x:=herm()) for _ in range(j+1)]
        rev=[herm() for _ in mats]
        u0=u1=np.eye(8)
        d=1.e-4
        for x,y in zip(mats,rev):
            u0=u0@expm(1j*x);u1=u1@expm(1j*(x+y*d))
        assert norm(u0-u1)<=d*sum(norm(y) for y in rev)
        assert norm(u0@omitted@adj(u0)-u1@omitted@adj(u1))<=2*norm(omitted)*norm(u0-u1)+1.e-11
    print("nested phase covariance and product derivatives passed")

if __name__=='__main__':
    test()
    slice_test()
    gauge()

