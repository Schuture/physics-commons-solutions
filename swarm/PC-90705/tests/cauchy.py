"""Finite mode and resolvent checks for the chiral complex CAR entropy coefficient."""
import numpy as np
from scipy.integrate import quad
from scipy.special import xlogy

def hardy(m):
    # normalized box functions in (0,1) and (1.7,3)
    r=np.linspace(0,1,m+1)
    a=np.r_[r[:-1],1.7+1.3*r[:-1]]
    b=np.r_[r[1:],1.7+1.3*r[1:]]
    def k(x):
        return xlogy(x,np.abs(x))-x
    v=k(b[:,None]-a)-k(b[:,None]-b)-k(a[:,None]-a)+k(a[:,None]-b)
    return .5*np.eye(2*m)+.5j/np.pi*v/np.sqrt((b-a)[:,None]*(b-a))

def rootinv(C):
    e,V=np.linalg.eigh(C)
    return (V*e**(-.5))@V.conj().T

def trace(t,C):
    m=len(C)//2
    A=C[:m,:m]
    B=C[m:,m:]
    X=C[:m,m:]
    V=rootinv(A+t*np.eye(m))@X@rootinv(B+t*np.eye(m))
    d=np.linalg.svd(V,compute_uv=False)
    val=-np.sum(np.log1p(-d*d))
    ev=np.r_[np.linalg.eigvalsh(A),np.linalg.eigvalsh(B)]
    ec=np.linalg.eigvalsh(C)
    alt=np.sum(np.log(ev+t)-np.log(ec+t))
    der=np.sum(1/(ev+t)-1/(ec+t))
    return val,der,abs(alt-val)

R=np.log(1.7*2/(.7*3))
v=quad(lambda t:np.log1p(1/t)**2,0,np.inf,epsabs=1e-10)[0]
assert abs(v-np.pi**2/3)<1e-8
print('Integral of the squared log',f'{v:.10f}')
print(' t     modes per side    log det ratio    derivative      exact limit      exact derivative   identity error')
for t in [.04,.3,1,4]:
    goal=R*np.log1p(1/t)**2/(4*np.pi**2)
    dgoal=-R*np.log1p(1/t)/(2*np.pi**2*t*(1+t))
    prev=0.
    for m in [1,2,4,8,16,32,64,128,256]:
        C=hardy(m)
        q,j,err=trace(t,C)
        assert abs(q-trace(t,np.eye(2*m)-C)[0])<1e-9
        assert prev-1e-10<=q<=goal+1e-9
        assert err<1e-9
        prev=q
        if m in (1,16,128,256):
            print(f'{t:5.2f}  {m:8d}    {q:14.9f}  {j:14.9f}  {goal:14.9f}    {dgoal:14.9f}   {err:.1e}')
    assert abs(q-goal)<max(2e-4,goal*.01)
    # diagonal of the smooth resolvent commutator
    beta=np.log1p(1/t)/(2*np.pi)
    def U(x):
        return np.exp(1j*beta*np.log((3-x)/(1.7-x)))
    x=np.linspace(.01,.99,36)
    step=1e-5
    val=U(x)*(U(x+step).conj()-U(x-step).conj())/(4j*np.pi*step)
    assert np.max(abs(val+beta/(2*np.pi)*(1/(1.7-x)-1/(3-x))))<1e-9
print('PASS')
