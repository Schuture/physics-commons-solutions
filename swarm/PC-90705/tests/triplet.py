"""Finite Fock checks for the spin-one line algebra and strip modes."""
import numpy as np
from scipy.special import expit
from scipy.integrate import quad
from math import pi,factorial
from collections import defaultdict

def psi(v,a,r,b):
    w=defaultdict(complex)
    assert r%2
    j=3*((abs(r)-1)//2)+a
    for i,x in v.items():
        if ((i>>j)&1)!=(r>0):
            w[i^(1<<j)]+=b*x*(-1)**((i%2**j).bit_count())
    return w
def combine(terms):
    w=defaultdict(complex)
    for u,x in terms:
        for i,z in x.items():
            w[i]+=u*z
    return {i:z for i,z in w.items() if abs(z)>1.e-13}
def J(v,a,n,level2=1):
    rng=range(-17,18,2)
    w=[]
    for l in range(level2):
        for r in rng:
            if abs(2*n-r)>17:continue
            # distinct offsets for the copies
            def mode(x):
                return int(np.sign(x)*(abs(x)+20*l))
            z=psi(v,(a+2)%3,mode(r),1.)
            g=psi(z,(a+1)%3,mode(2*n-r),-1j)
            w.append((1.,g))
    return combine(w)
def sq(v):
    return sum(abs(x)**2 for x in v.values())
def test():
    v={0:1.}
    for e in range(1,4):
        u=v
        for k in range(1,5):
            u=combine([(1.,J(u,0,1,e)),(1j,J(u,1,1,e))])
            goal=factorial(k)*np.prod([2*e-r for r in range(k)])
            print('level, powers, squared norm, predicted',2*e,k,sq(u),goal)
            assert abs(sq(u)-goal)<1.e-8
    for a in range(3):
        for b in range(3):
            for k in range(-2,3):
                for l in range(-2,3):
                    for v in [{0:1.},{1:1.,10:.2j}]:
                        w=combine([(1,J(J(v,b,l),a,k)),(-1,J(J(v,a,k),b,l))])
                        if a==b:
                            q=combine([(-k*int(k+l==0),v)])
                        else:
                            q=combine([(1j if (b-a)%3==1 else -1j,J(v,3-a-b,k+l))])
                        assert not combine([(1,w),(-1,q)])
    print('current commutators on low Fock vectors passed')
    # charge averaging, mixing, chirality and rotation tests
    x=np.linspace(-6,6,3001)
    f=lambda x:np.exp(-x*x)
    for t in [0.,.1,1.]:
        C=lambda g,x:.5*(g(x+t)+g(x-t))
        assert max(abs(2*C(lambda z:C(f,z),x)-.5*(f(x+2*t)+f(x-2*t))-f(x)))<1.e-13
    z=np.array([-.7,.1,1.9,2.8])
    for a in z:
        d=quad(lambda u:np.cos(u*a)/np.cosh(u/2),-100,100,epsabs=1.e-11)[0]
        v=quad(lambda u: np.sin(u*a)/np.sinh(u/2) if u else 2*a,0,100,epsabs=1.e-11)[0]
        assert abs(d-2*pi/np.cosh(pi*a))<1.e-9 and abs(v-pi*np.tanh(pi*a))<1.e-9
    p=np.arange(-200,201)/31
    q=expit(-2*pi*p)
    c=.5/np.cosh(pi*p)
    assert max(abs(q*(1-q)-c**2))<1.e-15

def entropy(x):
    p=np.clip(x,1.e-16,1-1.e-16)
    return -p*np.log(p)-(1-p)*np.log1p(-p)
def bands(b,T):
    # bandlimit real antiperiodic modes on an interval, evaluate their
    # Fourier transforms on an oversampled line grid
    modes=(np.arange(-b,b)+.5)*2*pi/T
    step=2*pi/(16*T)
    p=np.arange(-16*(b+180),16*(b+180))*step
    u=np.sinc((p[:,None]-modes)*T/(2*pi))*np.sqrt(T*step/(2*pi))
    F=expit(-2*pi*p)
    G=.5/np.cosh(pi*p)
    A=u.T@(F[:,None]*u)
    B=u.T@(G[:,None]*u)
    D=u.T@((1-F[:,None])*u)
    P=np.block([[A,1j*B],[-1j*B,D]])
    v=np.linalg.eigvalsh(P)
    w=np.linalg.eigvalsh(A)
    assert min(v)>-1.e-8 and max(v)<1+1.e-8
    single=entropy(w).sum()/(2*T)
    pair=entropy(v).sum()/(2*T)
    diag=entropy(expit(-2*pi*modes)).sum()/(2*T)
    print(T,b,'%.7f %.7f %.7f %.7f'%(single,pair,diag,1/24))
    return single,pair
if __name__=='__main__':
    test()
    e=quad(lambda x:entropy(expit(-2*pi*x)),0,25)[0]/(2*pi)
    assert abs(e-1/24)<1.e-11
    print('thermal integral, per real chirality and cut',e)
    print('log width, positive modes, one-side entropy/width, joint/width, diagonal/width, target')
    for T in (12,30,70,160,350):
        s,d=bands(int(.32*T),T)
    assert abs(s-1/24)<.005 and d<.015
    print('PASS')

