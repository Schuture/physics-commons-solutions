"""Forward density, continuation, and a non-scalar line shape (Sections 41–43).
This checks the algebra on finite Fourier arrays and integral models.
"""
import itertools
import numpy as np
from numpy.linalg import eigvalsh,norm
from scipy.linalg import expm
from scipy.integrate import quad_vec
rng=np.random.default_rng(412941)
np.set_printoptions(precision=7,suppress=True)
def on_shell(z,h):
    # Incident n=e_1. Remove t^-2 from the Maxwell symbol.
    t=h+np.zeros_like(h)
    d=h.shape[-1]
    M=z*z*np.eye(d-1)-t[...,1:,None]*t[...,None,1:]
    return M/np.where(np.linalg.norm(h,axis=-1)>1.e-12,
                     (h*h).sum(axis=-1)+2*z*h[...,0],1)[...,None,None]
def small(d):
    # Random scalar Fourier input. Several coherent aliases per wave number.
    size=(4,3) if d==2 else (2,2,2)
    rr=np.stack(np.meshgrid(*(np.arange(n) for n in size),indexing='ij'),axis=-1).reshape(-1,d)
    k=2*np.pi*rr/np.array(size)
    N=len(k)
    neg=np.ravel_multi_index(tuple((-rr%np.array(size)).T),size)
    U=np.exp(-1j*k@rr.T)/np.sqrt(N)
    P=0
    for g in itertools.product(range(-2,2),repeat=d):
        h=k+np.array(g)*2*np.pi
        s=np.exp(-.06*(h*h).sum(axis=-1))
        s[(abs(h)>2*np.pi+.1).any(axis=-1)]=0.
        s[norm(h,axis=1)<1.]=0.
        P+=s[:,None,None]*on_shell(.33+.825j,h)
    X=np.array(list(itertools.product([-1,1],repeat=N)))
    total=(abs(X@U.T)**2-1)@P.reshape(N,-1)/np.sqrt(N)
    total=total.reshape(len(X),d-1,d-1)
    def gram(x,y):
        return np.mean(x.conj().swapaxes(-1,-2)@y,axis=0)
    want=gram(P,P)+gram(P[neg],P)-2*gram(P.mean(axis=0,keepdims=True),P.mean(axis=0,keepdims=True))
    err=norm(gram(total,total)-want)
    print('finite covariance d, signs, alias error, eig',d,len(X),err,eigvalsh(want))
    assert err<2.e-13
def continuum(d):
    # Quadrature on fixed rays in a high-frequency sector, no aliases here.
    n=32
    if d==2:
        t=np.pi+np.linspace(-.88,.88,n)
        w=np.column_stack((np.cos(t),np.sin(t)))
    else:
        th=np.linspace(-.85,.85,n)
        az=.4*np.arange(n)
        w=np.column_stack((-np.cos(th),np.sin(th)*np.cos(az),np.sin(th)*np.sin(az)))
    t=1.12
    p=-2*t*w[:,0]
    def spectral(h):
        r=norm(h,axis=-1)
        return np.maximum((r-1.)*(2.4-r),0)**3*(1+.2*h[...,1]**2+.1*h[...,-1]**2)
    h=p[:,None]*w
    M=t*t*np.eye(d-1)-h[:,1:,None]*h[:,None,1:]
    C=np.pi*p**(d-3)*spectral(h)**2/(-2*w[:,0])
    base=(C[:,None,None]*(M@M)).mean(axis=0)
    print('ray cut d, leading',d,eigvalsh(base))
    rho=np.linspace(1.,2.4,36001)
    rho=(rho[1:]+rho[:-1])/2
    print('  eps, eigenvalues of eps*sum, relative error, eps*L1^2')
    for eps in [.06,.012,.0024,.00048,.000096]:
        A=np.zeros((d-1,d-1),dtype=complex)
        B=0.
        for i in range(0,n,4):
            h=w[i:i+4,None,:]*rho[None,:,None]
            F=on_shell(t+1j*eps,h)*spectral(h)[...,None,None]
            G=F.conj().swapaxes(-1,-2)@F
            A+=((rho**(d-1))[None,:,None,None]*G).mean(axis=(0,1))*1.4*4/n
            B+=(norm(F,axis=(-1,-2))*rho[None,:]**(d-1)).mean()*1.4*4/n
        err=norm(eps*A-base)/norm(base)
        print(' ',eps,eigvalsh(eps*A),err,eps*B*B)
    assert err<.01 and eigvalsh(base)[0]>0
def nonnormal():
    # Branch crossing perturbed by a nonnormal self-energy.
    L=np.array([[.9,.28],[.28,-.9]])
    T=np.array([[.3,-.12j],[.12j,-.1]])
    S=np.array([[.2+.22j,.12+.029j],[.12+.029j,.4-.11j]])
    print('matrix distribution test. size, L1, scaled L2^2, error')
    I=np.eye(2)
    for s in [.18,.067,.023,.007]:
        y=1.3*s**4
        def f(r):
            A=r*I+s*(L+r*T)-1j*y*I-y*S
            R=np.linalg.inv(A)
            return np.r_[((1+.1*r)*R).ravel(),norm(R),y*norm(R)**2]
        val,_=quad_vec(f,-1.,1.,epsabs=2.e-7,epsrel=1.e-7,limit=2000,
                         points=list(s*eigvalsh(L)))
        diff=norm(val[:4].reshape(2,2)-(1j*np.pi+.2)*I)
        print(' ',s,*val[4:].real,diff)
        assert val[4].real<5*(1+abs(np.log(y))) and val[5].real<11
    assert diff<.03
    # Noncommuting real split and dissipative part in scaled signal.
    H=np.array([[.2,.6j],[-.6j,-.1]])
    C=np.array([[.6,.08],[.08,.2]])
    B=H-1j*C
    print('time signal. T, integral error, norm and upper bound')
    for t in [0,.3,1.,2.]:
        def f(x):
            R=np.linalg.inv(B-x*I)
            return np.exp(-1j*x*t)*R.conj().T@C@R/np.pi
        val,_=quad_vec(f,-750,750,epsabs=1.e-8,limit=2000)
        err=norm(val-expm(-1j*t*B))
        b=np.exp(-t*eigvalsh(C)[0])
        print(' ',t,err,norm(val,2),b)
        assert norm(val,2)<=b+.001 and err<.001
for d in (2,3):
    small(d)
    continuum(d)
nonnormal()
