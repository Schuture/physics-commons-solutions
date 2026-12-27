"""Checks of secant identities, phase detection by shortest gaps and averaging."""
import numpy as np
import mpmath as mp
from stealth import exp_off
from check_freeband import r,v,m,b as b32,delta,sphere

def D(t):
    return np.diag(np.exp(.5j*np.array([t,-t])))
def norm(x):
    return np.max(abs(x))

def secant():
    rng=np.random.default_rng(304005)
    p,q=.72,.75
    for s in [1.e-2,1.e-3,1.e-4]:
        Q,T,P,R=exp_off(s*(rng.normal(size=4)+1j*rng.normal(size=4)))
        M=T@D(p)@np.linalg.inv(Q)
        Z=R@D(q)@np.linalg.inv(P)
        V=np.linalg.inv(Q)@P
        V1=np.linalg.inv(T)@R
        lhs=np.exp(.5j*(p+q))*V[0,1]-V1[0,1]
        rhs=-(np.linalg.inv(T)@(Z-M)@P)[0,1]*np.exp(.5j*q)
        def z(M):return M[0,1]/M[0,0]
        err=norm(z(P)-z(Q)-V[0,1]/(Q[0,0]*P[0,0]))
        print('secant phase, normalized gauge errors',abs(lhs-rhs),err)
        assert max(abs(lhs-rhs),err)<1.e-12

def asymptote(gaps,b,lam,W):
    # tau is imaginary host wave number. Host gaps exclude the positive-width layers.
    # Evaluate trace divided by its leading host term by replacing propagation by
    # diag(exp(-2*tau*g),1) and the inclusion by its ratio to its 22 entry.
    mp.mp.dps=120
    N=len(gaps)
    shortest=min(gaps)
    cnt=sum(gap==shortest for gap in gaps)
    for tau in (30,90,200):
        if b:
            n=mp.sqrt(1+mp.mpf(lam))
            z=tau*mp.mpf(b)*n
            ch=mp.cosh(z)
            si=mp.sinh(z)
            F=mp.matrix([[ch,si/(n*tau)],[n*tau*si,ch]])
        else:F=mp.matrix([[1,0],[W,1]])
        C=mp.matrix([[1,1],[-tau,tau]])
        U=C**(-1)*F*C
        U=U/U[1,1]
        A=mp.eye(2)
        for g in gaps:
            A=mp.diag([mp.exp(-2*tau*mp.mpf(float(g))),1])*U*A
        res=(A[0,0]+A[1,1]-1)/(U[0,1]*U[1,0]*mp.exp(-2*tau*mp.mpf(float(shortest))))
        print('b, tau, shortest count, ratio',b,tau,cnt,mp.nstr(res,12))
    assert abs(res-cnt)<.06

def contraction():
    for h in [1,3,19,1003]:
        t=np.linspace(0.,1.,500000,endpoint=False)
        f=1.5*t+.25*t*t
        # 1.5 <= f' <= 2, so mass >= .5 on an arc of length 1.75
        fst=abs(np.exp(1j*h*f).mean())
        bound=1-.875*(1-abs(np.sinc(h*1.75/(2*np.pi))))
        print('harmonic, modulus, interval bound',h,fst,bound)
        assert fst<=bound+1.e-5
    u=np.array([.01,.02,np.sqrt(1-.01**2-.02**2)])
    a=.5*v@u
    h=np.argmin(np.roll(a,-1)-a)
    z0=np.zeros(r.shape[1]);z0[0]=1.
    z1=r[h]-r[(h+1)%m]
    z1/=np.linalg.norm(z1)
    def gap(z):
        d=a+delta*r@z
        return np.min((1.+np.roll(d,-1)-d)/m-b32)
    print('two periodic shortest gaps, difference',gap(z0),gap(z1),gap(z0)-gap(z1))
    assert gap(z0)-gap(z1)>.85*delta/m
    for R in [10,30,100]:
        print('selected local tests, iid upper bound',R,(1-.08*.13)**R)
if __name__=='__main__':
    secant()
    asymptote([.02,.96,.02,.96],.01,4.,0.)
    asymptote([.03,.97,.03,.97],0.,0.,.52)
    contraction()
