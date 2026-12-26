"""Tests for temperature and size interpolation in XXIX. No proof by floating point."""
from math import log, exp
import numpy as np
from scipy.special import logsumexp
from scipy.linalg import eigh
from doubling_checks import basis
from uv_checks import heisenberg
rng=np.random.default_rng(3495)
def holder():
    hi=0; hh=0
    for trial in range(800):
        k=rng.integers(3,40);n=2*rng.integers(4,30);a=2*(n//4)
        lam=rng.uniform(-1,1,k)
        lam[0]=rng.choice([-1.,1.])
        B=rng.normal(size=(k,k));B=(B+B.T)/2
        mu=np.linalg.eigvalsh(B)
        s=lambda l:np.sum(np.abs(lam[1:])**l)
        q=lambda l:2*np.log1p(s(l))-np.log1p(s(2*l))
        alpha=2/(n-a)
        z=s(n-2)/(s(n)**(1-alpha)*s(a)**alpha)
        assert z<=1+1.e-12 and np.log1p(s(a))<=q(a)+1.e-14
        hh=max(hh,z)
        for l in [n,n-2,2*n]:
            U=np.sum(mu**l)**(1./l)
            tail=np.dot(np.diag(B)[1:],lam[1:]**(l-1))
            H=U*s(l)**(1-1/l)
            hi=max(hi,abs(tail)/H)
            assert abs(tail)<=H*(1+1.e-12)
            lead=B[0,0]/lam[0]
            c=(lead+tail)/(1+s(l))
            assert abs(c-lead)<=H+U*s(l)+1.e-12
    print('max ratios deleted numerator and size interpolation',hi,hh)
def torus(S,n):
    b=int(2*S);d=b+1
    H=heisenberg(S,n).toarray().real
    E,U=eigh(H)
    gap=E[1]-E[0]
    E-=E[0]
    X=np.kron((basis(S)[1]/1j).real/S,np.eye(d**(n-1)))
    X=(U.T@X@U)**2
    print('S,n',S,n,'gap',gap)
    for T in [.8,5.,12.,20.,40.]:
        r=T/4
        R=lambda t:np.exp(-t*E).sum()
        C=np.exp(-(T-r)*E)@X@np.exp(-r*E)/R(T)
        C0=X[0]@np.exp(-r*E)
        assert abs(C-C0)<=2*(R(T/2)-1)+1.e-12
        assert C0>=np.exp(-r*gap)/(b*n)**2-1.e-12
        if R(T/4)<=2:
            assert abs(C-C0)<=2*np.exp(-T*gap/4)+1.e-12
        assert gap>=2/n-1.e-12
        if n==4:
            F=logsumexp(-T*eigh(H,eigvals_only=True))
            F2=logsumexp(-T*eigh(heisenberg(S,2*n).toarray().real,eigvals_only=True))
            q=2*F-F2
            assert -1.e-9<=q<=d**2*T+1.e-9
            print('  T, q, cut bound',T,q,d**2*T)
def scalar():
    for n,B in [(10**21,4),(10**40,10**5),(10**72,10**20)]:
        u=log(n);T=800*n*u
        for x in (1.e6*u,1.e6*u*B,2*n/(1.e9*B)):
            delta=x*1.e9*B/n
            assert delta<=2.00001
            r=n/(1.e11*B)
            assert abs(r*delta/x-.01)<1.e-15
            tau=log(T)-x
            z=log(2000)+2*u
            assert tau<log(2)-8*u
            assert log(2)+2*z+tau<-.9*x
            assert log(2)+z+20*(tau+z)<-19*x
            assert min(n/120,n*delta/(480000*B))>2000*x
            assert log(T)-18*x<-16*x
            assert -T*delta/4+log(2)<-100*x
            assert log(4)+x+u<1.01*x
            assert log(7)+1.01*x-15*x/4<-2*x
            assert log(6*T)-.9*x<-x/2
            a=2*(n//4);alpha=2/(n-a)
            if x>=1.e6*B*u:
                assert -(1-alpha)*x/3+alpha*B*T<-x/4
            for l in (n-2,n,2*n):
                assert T/4>=50*l*log(l)
                assert 2*log(l)+log(B)+log(2)-(T/4-r)*2/l<log(.01)
            assert log(1000)-x/8<-x/100-3*u
            assert (log(2)+log(4)+3*u)/r<=1.e12*B*u/n
            assert 2*(1.e15-1.e12)*u>=1.e15*log(2*n)
            print('n,B,x,delta',n,B,x,delta,'log bound, in x units:',(log(2)+z+20*(tau+z))/x)
if __name__=='__main__':
    holder()
    torus(.5,4);torus(.5,8);torus(1,6)
    scalar()

