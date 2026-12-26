"""Trigonometric Bethe algebra, edge estimates in BETHE.md. Floating point only."""
import numpy as np
from scipy.optimize import root
from spin import bits, H, F, T
from numpy import sin, cos, pi

def roots(N,k,z=0.0):
    n = N//2-k
    q = np.arange(1,n+1)-(n+1.)/2
    def equations(x):
        y = x[:,None]-x[None,:]
        if z:
            p = np.arctan(np.tanh(z*x)/np.tan(z/2))
            v = np.arctan(np.tanh(z*y)/np.tan(z))
        else:
            p = np.arctan(2*x)
            v = np.arctan(y)
        return (N*p-v.sum(axis=1))/pi - q
    def jac(x):
        K=1./(1+(x[:,None]-x[None,:])**2)
        return (np.diag(2*N/(1+4*x*x)-K.sum(axis=1))+K)/pi
    u0 = np.arcsinh(np.tan(2*pi*q/N))/pi
    sol = root(equations,u0,jac=(None if z else jac),tol=2e-12)
    u = (sol.x-sol.x[::-1])/2
    assert np.max(abs(equations(u))) < 1e-9 and np.all(np.diff(u)>0)
    return u

def L(t,z):
    a,b,c=sin(z-t),sin(t),sin(z)
    return np.array([[a,0,0,0],[0,b,c,0],[0,c,b,0],[0,0,0,a]])

def mono(N,t,z):
    R = L(t,z).reshape(2,2,2,2).transpose(0,2,1,3)
    M=np.eye(2).reshape(2,2,1,1)
    for i in range(N):
        M=np.einsum('abij,bckl->acikjl',M,R).reshape(2,2,2**(i+1),2**(i+1))
    return M

def checkcommute(z):
    N=3
    w=.2-.2j
    t=.3+.1j
    f=lambda w: sin(z-w)/sin(w)
    g=lambda w: sin(z)/sin(w)
    A,B,C,D=mono(N,w,z).reshape(4,2**N,2**N)
    a,b,c,d=mono(N,t,z).reshape(4,2**N,2**N)
    mats=[B@b-b@B,A@b-f(t-w)*b@A+g(t-w)*B@a,D@b-f(w-t)*b@D+g(w-t)*B@d]
    P=np.eye(4)[[0,2,1,3]]
    R=np.kron(L(w-t,z),np.eye(2))
    P=np.kron(P,np.eye(2))
    m=P@np.kron(np.eye(2),L(w,z))@P
    n=np.kron(np.eye(2),L(t,z))
    mats.append(R@m@n-n@m@R)
    return np.max(np.abs(mats))

def checkbethe(N,k,z):
    u=roots(N,k,z)
    n=len(u)
    t=z/2-1j*z*u
    psi=np.eye(2**N,dtype=complex)[0]
    for v in t[::-1]:
        psi=(mono(N,v,z)[0,1]@psi)/sin(z)**N
    sel=bits(N).sum(axis=1)==n
    assert np.linalg.norm(psi)>1e-8
    psi=psi/np.linalg.norm(psi)
    p=psi[sel]
    p=p*abs(p[0])/p[0]
    errphase=np.max(abs(p-abs(p)))
    if z==pi/2:
        x=np.array([np.flatnonzero(b)+1 for b in bits(N)[sel]])
        q=sin(t)/sin(z-t)
        kets=np.linalg.det(q[None,None,:]**(N-x[:,:,None]))
        assert np.linalg.norm(kets-psi[sel]*np.vdot(psi[sel],kets))<1e-9
        for h in q[:1]:
            C=h*np.eye(N,dtype=complex)
            for d in range(1,N):
                C+=np.diag(np.full(N-d,(1+h*h)*h**(d-1)),d)
            for g in q[1:]:
                u1=g**np.arange(N-1,-1,-1)
                u2=h**np.arange(N-1,-1,-1)
                assert np.linalg.norm(C@u1-(1+h*g)/(g-h)*u1+(1+h*h)/(g-h)*u2)<1e-9
    errs=[]
    for x in [-.23,.55]:
        w=z*(1-x)/2
        M=mono(N,w,z)
        T0=M[0,0]+M[1,1]
        Q=lambda x: np.prod(sin(z*(x/2-1j*u)))
        lam=(-1)**n*(sin(z-w)**N*Q(x-2)+sin(w)**N*Q(x+2))/Q(x)
        errs.append(np.linalg.norm(T0@psi-psi*lam)/abs(lam))
    return max(errphase,*errs)

def evaluate(N,k):
    u=roots(N,k)
    d=len(u)%2
    D=(2*N-np.sum(1/(1+u*u)))/pi
    assert D>0
    row=np.log(2)+d*np.log(pi*D)+np.log1p(1/u[u>0]**2).sum()
    E=N/4-np.sum(2/(1+4*u*u))
    if N<=10:
        sel=bits(N).sum(axis=1)==len(u)
        lam=np.linalg.eigvalsh(T(N)[np.ix_(sel,sel)])[-1]
        assert abs(np.log(lam)+N*np.log(2)-row)<1e-10
        assert abs(np.linalg.eigvalsh(H(N)[sel][:,sel].toarray())[0]-E)<1e-10
    # N int_0^infty e(x)rho(x) dx and cross term by half-line identity
    from scipy.integrate import quad
    def rho(x): return np.exp(-pi*x)/(1+np.exp(-2*pi*x))
    def e(x): return (N*np.arctan(2*x)-np.arctan(x-u).sum())/pi-np.sum(u<x)+len(u)/2
    J=k*k/4-d/8-N*quad(lambda x:e(x)*rho(x),0,16,
                            epsabs=1e-13,limit=N+200,points=u[u>0])[0]
    B=np.log(N)/pi
    scale=np.log(N)**(1 if k else 3)
    if N>=16:
        X=B-.8
        grid=np.linspace(.0,X,180) if X>0 else np.zeros(1)
        ep=(2*N/(1+4*grid**2)-(1/(1+(grid[:,None]-u[None,:])**2)).sum(axis=1))/pi
        assert np.min(ep/(N*rho(grid)))>.5
        assert u[-1] < B+1
    rate=N*(row-N*F)-pi/6+pi*k*k
    unit=N*(E-N*(.25-np.log(2)))+pi*pi/12-pi*pi*k*k/2
    return u[-1]-B, J*scale, rate*scale,unit*scale,(rate+2*unit/pi)

def main():
    print('Trigonometric RLL, commutations, Perron vectors, eigenvalues')
    for z in [.33,.93,pi/2-.001,pi/2]:
        err=max([checkcommute(z)]+[checkbethe(N,k,z) for N in [4,6,8] for k in [0,1]])
        assert err<1e-9
        print(f'zeta={z:.8f}  max error {err:.3e}')
    print('Rational roots. Scale = (log N)^3 for k=0, log N for k=1.')
    print(' k    N      max root-B     scale*J       scale*rowerr  scale*Eerr     raw combined')
    for k in (0,1):
        for N in [4,6,8,10,16,32,64,128,256,512,1024]:
            r=evaluate(N,k)
            print(f'{k:2d} {N:4d} '+''.join(f'{x:14.7g}' for x in r))
    print('PASS')

if __name__=='__main__': main()
