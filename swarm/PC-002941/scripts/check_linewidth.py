"""Small tests for the vector linewidth extension.
Commutator, angular, high-mode, matrix radial boundary and spectral identities.
"""
import numpy as np
from scipy.integrate import quad_vec
from scipy.optimize import brentq
import itertools,math
from check_bulk import unit_sphere
pi=np.pi
def norm(A):return np.linalg.norm(A,2)

def commutators(d,N):
    # Finite cube, scalar dipole entry with fixed positive self term.
    x=np.indices((N,)*d).reshape(d,-1).T.astype(float)
    k=.12
    D=x[:,None,:]-x[None,:,:]
    v=D[:,:,0]
    r=np.maximum(1.,np.linalg.norm(D,axis=-1))
    n=len(x)
    K=np.exp(-k*k*r*r)*(d*v*v/r**2-1.)/(r**d)
    np.fill_diagonal(K,0.)
    A=1.4*np.eye(n)+.031*K
    B=np.linalg.inv(A)
    rng=np.random.default_rng(496)
    print('spatial block commutators',d,n)
    for m in [d,d+2]:
        # ad^m(R) = -R Sum_{l>=1} C(m,l) ad^l(A) ad^{m-l}(R)
        C=0.
        for l in range(1,m+1):
            C=C+math.comb(m,l)*(v**l*A)@(v**(m-l)*B)
        err=norm((v**m*B)+B@C)
        print('   order, inverse commutator error, max weighted entry',m,err,np.max(abs(v**m*B)))
        assert err<1.e-10
        # Test Young exponents used in the interpolation. Infinite-lattice
        # convolution is restricted to observed shifts for numerical evaluation.
        tau=1-.006/d
        xx=np.indices((2*N-1,)*d).reshape(d,-1).T.astype(float)-(N-1.)
        length=np.maximum(1.,np.linalg.norm(xx,axis=-1))
        base=.031*np.exp(-k*k*length**2)*abs(d*xx[:,0]**2/length**2-1.)/length**d
        f=rng.normal(size=n)
        loss=0.
        for i in range(1,m+1):
            l=1
            p0=1/(.5+.5*tau-tau*(i-l)/m)
            p1=1/(.5+.5*tau-tau*i/m)
            q=1/(1-tau*l/m)
            u=(v**l*A)@f
            bound=np.linalg.norm(xx[:,0]**l*base,q)*np.linalg.norm(f,p0)
            normalized=u/max(np.max(abs(u)),1.e-15)
            value=np.linalg.norm(normalized,p1)*np.max(abs(u))
            assert value<=bound+1.e-10
            loss+=l-d*tau*l/m
        assert abs(loss-(m-d+.006))<1.e-11
        print('   summed exponents',loss)

def matrix_shell():
    # Eigenvalue splitting is larger than damping. Log is taken on lower side.
    I=np.eye(2)
    B=np.array([[.13,.38],[.38,-.2]])
    C=np.array([[.32,-.13],[-.13,-.22]])
    D=np.array([[-.16,.25],[.25,.16]])
    for eps in [.2,.06,.012,.003]:
        eta=eps**4
        F=lambda s:s*I+eps*(B+s*C+s**2*D)
        def Q(s):
            a,V=np.linalg.eigh(F(s))
            return (V*np.log(a-1j*eta))@V.T
        roots=[brentq(lambda s:np.linalg.eigvalsh(F(s))[i],-.8,.8) for i in range(2)]
        # Use a geometric mesh around both roots for joint real/imag integration.
        c=[-.8,.8]
        for x in roots:
            t=eta
            while t<2:
                c.extend([x+t,x-t])
                t*=7
        pts=sorted(x for x in c if -.8<x<.8)
        def integrands(s):
            val,V=np.linalg.eigh(F(s));z=val-1j*eta
            a=np.log(z)
            ds=V.T@(C+2*s*D)@V
            Dlog=np.diag(1./z)
            Dlog[0,1]=Dlog[1,0]=(a[0]-a[1])/(val[0]-val[1])
            diff=V@(eps*ds*Dlog)@V.T
            inv=(V*(1./z))@V.T
            return np.stack([inv,diff,np.abs(diff),np.abs(inv),np.abs(inv)**2])
        A,E,absE,absA,sq=quad_vec(integrands,-.8,.8,points=pts,epsabs=1.e-9,epsrel=1.e-9,limit=4000)[0]
        identity=norm(A+E-Q(.8)+Q(-.8))
        L=1+abs(np.log(eta))
        print(f'matrix radial eta={eta:.5g} log identity={identity:.5g}, error to i*pi={norm(A-1j*pi*I):.5g} Dlog error integral/(eps log^2)={norm(absE)/(eps*L*L):.5g} norm L1/log={norm(absA)/L:.5g} eta L2^2={eta*norm(sq):.5g}')
        assert identity<1.e-4 and norm(absE)<3*eps*L*L and norm(absA)<8*L and eta*norm(sq)<7 and norm(A-1j*pi*I)<8*eps

def group_check(d):
    e=np.eye(d)
    rng=np.random.default_rng(342)
    M=rng.normal(size=(d,d));M=M+M.T
    G=[np.diag(k)@e[list(p)] for p in itertools.permutations(range(d)) for k in itertools.product([-1,1],repeat=d)]
    A=[T@M@T.T for T in G]
    cov=sum(a@a for a in A)/len(A)
    alpha=np.trace(M@M)/d
    n,w=unit_sphere(d,28)
    P=np.einsum('i,ij,ik->jk',w,n,n)/sum(w)
    transverse=sum(a@(e-P)@a for a in A)/len(A)
    diff=norm(transverse-(1-1/d)*alpha*e)
    offsets=[tuple(T@(1+np.arange(d)+i*d)) for i in range(2) for T in G]
    print('  cubic clusters',len(offsets),'angular test',diff,'tensor variance',alpha)
    assert len(set(offsets))==2*len(G)
    assert diff<1.e-12 and norm(cov-alpha*e)<1.e-12

def high_test(d):
    # Finite vector projection. Compare the analytic Feshbach formula to direct inversion.
    rng=np.random.default_rng(4364+d)
    n=11;kap=.04
    q=np.r_[np.array([1.,1.4,2.4,3.8])*kap,np.linspace(.3,1.1,n-4)]
    theta=rng.normal(size=(n,d))
    theta/=np.linalg.norm(theta,axis=1)[:,None]
    P=theta[:,:,None]*theta[:,None,:]
    e=np.eye(d*n);T=np.eye(d)-P
    A=np.einsum('ij,iab->iajb',np.eye(n),q[:,None,None]**2*T).reshape(n*d,n*d)
    y=np.linalg.qr(rng.normal(size=(d*n,d*3))+1j*rng.normal(size=(d*n,d*3)))[0]
    indicator=y@y.conj().T;lam=1.18
    chi=np.repeat(np.clip(3.-q/kap,0,1),d)
    X=np.diag(chi)
    z=kap**2*.85+1j*kap**(d+2)
    R0=np.linalg.inv(A-z*e)
    K=-z*(e-X@X)@R0
    U=z*lam*X@indicator@np.linalg.solve(e+lam*K@indicator,X)
    r=np.linalg.inv(A-z*e-U)
    G=np.linalg.inv(A-z*(e+lam*indicator))
    err=norm(r[:d,:d]-G[:d,:d])/norm(G[:d,:d])
    # Probability identity for the physical projected initial field.
    w=e+lam*indicator
    a,V=np.linalg.eigh(w)
    u=(V*(a**-.5))@V.conj().T
    v=(V*(a**.5))@V.conj().T
    incoming=np.zeros(n*d);incoming[:d]=T[0]@np.eye(d)[0];incoming/=np.linalg.norm(incoming)
    vals,F=np.linalg.eigh(u@A@u)
    mass=(F.conj().T@(u@incoming)).conj()*(F.conj().T@(v@incoming))
    abs2=abs(F.conj().T@(v@incoming))**2
    cross=max(abs(mass-vals*abs2/kap**2))
    assert err<1.e-10 and cross<1.e-10 and abs(mass.sum()-1)<1.e-10
    print('  vector high inverse comparison',d,err,'cross weights',cross,'mass',mass.real.sum())

def matrix_counterterm():
    # Noncommuting self-energy contraction. Check the adjacent-pair identity
    # in mean at order four under an exactly summed non-Gaussian distribution.
    rng=np.random.default_rng(809)
    n,d=4,3
    M=np.array([rng.normal(size=(d,d)) for _ in range(3)])
    M=M+M.transpose(0,2,1)
    bits=np.array(list(itertools.product([-1.,1.],repeat=n)))
    W=bits[:,:,None,None]*M[0]+np.roll(bits,1,axis=1)[:,:,None,None]*M[1]+(bits*np.roll(bits,2,axis=1))[:,:,None,None]*M[2]
    Q=np.kron(np.exp(2j*pi*np.outer(np.arange(n),np.arange(n))/n)/np.sqrt(n),np.eye(d))
    W=np.stack([Q.conj().T@np.einsum('ij,iab->iajb',np.eye(n),w).reshape(n*d,n*d)@Q for w in W])
    R=np.linalg.inv(np.einsum('ij,iab->iajb',np.eye(n),rng.normal(size=(n,d,d))).reshape(n*d,n*d)+4j*np.eye(n*d))
    S=(W@R@W).mean(axis=0)
    eye=np.eye(n*d)
    v0=eye;v1=R@W
    v2=v1@v1-R@S;v3=v1@v2-R@S@v1
    v4=v1@v3-R@S@v2
    rhs=(v1@v1@v1@v1).mean(axis=0)-R@S@R@S-(R@W@R@S@R@W).mean(axis=0)
    err=norm(rhs-v4.mean(axis=0))
    off=S-np.einsum('ij,iajb->iajb',np.eye(n),S.reshape(n,d,n,d)).reshape(n*d,n*d)
    print('  noncommuting order 4 residual',err,'off-block',norm(off))
    assert err<1.e-9 and norm(off)<1.e-10

if __name__=='__main__':
    commutators(2,12);commutators(3,6)
    matrix_shell()
    for d in [2,3]:
        group_check(d)
        high_test(d)
    matrix_counterterm()
    print('All vector linewidth checks passed.')
