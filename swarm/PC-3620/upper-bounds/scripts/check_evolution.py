#!/usr/bin/env python3
"""Checks for the forward interaction estimates in the planar bound."""
import os
for key in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
    os.environ[key]='1'
import numpy as np
import scipy.linalg as la
from math import pi
rng=np.random.default_rng(22496)
stats={}
def test(name,x,y,atol=2e-11):
    assert x<=y+atol*(1+abs(y)),(name,x,y)
    n,m=stats.get(name,(0,0))
    stats[name]=n+1,max(m,x/y if y>0 else 0.)
def equal(name,x,y,tol=1e-10):
    test(name,la.norm(x-y),tol*max(1,la.norm(y)),atol=1e-14)
def d(p):
    return np.sqrt(1-p*p)
def g(p):
    return 1/np.sqrt(2*d(p))
def phase(a,b,D):
    # integral of exp(i*s*D) from a to b, also for complex D.
    return (b-a)*np.sinc((b-a)*D/(2*pi))*np.exp(.5j*(a+b)*D)
def shape(p,u,v,a,b):
    return phase(a,b,v+u*(2*p+u)/(d(p)+d(p+u)))*g(p)*g(p+u)
def derivative_checks():
    z,w=np.polynomial.legendre.leggauss(480)
    for T in [1,9,70,256,1024]:
        for Q in [1/T,.01,.12,.5,1.]:
            if Q<1/T: continue
            u=Q*rng.uniform(.5,1)
            p=-u/2+z*(.75-u/2)
            for f in [0.,.02,-.1]:
                rho=1/(64*T*Q)
                bound=(10*np.sqrt(T/Q))**2
                for shift in [0.,1j*rho,rho*np.exp(1j*pi/6),-rho]:
                    for a,b in [(0,T),(0,T/2),(T/2,T)]:
                        value=abs(shape(p+shift,u,f,a,b))**2@w*(.75-u/2)
                        test('complex shift integral',value,bound)
                for sh in [rho,-1j*rho,np.exp(1.5j)*rho]:
                    test('phase derivative',(abs((d(p+sh)-d(p+u+sh))-(d(p)-d(p+u)))).max(),5*rho*Q)
    # Taylor expansion of the two operator products at given momenta.
    for j in range(200):
        T=rng.uniform(300,3000)
        Q=1.1/T
        R=1.4/T
        u,v=(rng.random()-.5)*Q*2,(rng.random()-.5)*R*2
        p=rng.uniform(-.33,.33)
        s,r=rng.uniform(-3/T,3/T,2)
        a=lambda p:shape(p,u,s,0,T/2)
        b=lambda p:shape(p,v,r,T/2,T)
        def difference(fun,y,x,h):
            th=np.arange(64)*2*pi/64
            vals=fun(y+h*np.exp(1j*th))
            return sum(-(-x/h)**k*np.mean(vals*np.exp(-1j*k*th)) for k in range(1,35))
        lhs=a(p+v)*b(p)-b(p+u)*a(p)
        rhs=difference(a,p+v,v,1/(64*T*Q))*b(p)-difference(b,p+u,u,1/(64*T*R))*a(p)
        equal('Taylor product identity',lhs,rhs,5e-9)
def adj(A):
    return A.conj().T
def one(A):
    return la.svdvals(A).sum()
def bracket(A,B):
    return A@B-B@A
def exponential(A):
    return la.expm(1j*A)
def integral(H,V,l,r):
    s,U=la.eigh(H)
    return U@((adj(U)@V@U)*phase(l,r,s[:,None]-s[None,:]))@adj(U)
def randomhermitian(n):
    A=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    A=(A+adj(A))*.5
    return A/la.norm(A,2)
def dynamic_checks():
    for rep in range(35):
        n=9
        eps=rng.uniform(.01,.45)
        p=np.linspace(-.34,.34,n)
        cells=np.arange(n)//3
        mask=cells[:,None]==cells[None,:]
        B=randomhermitian(n)
        D=B*mask
        W=B-D
        A=np.diag(rng.normal(size=n)-d(p))
        H=A-eps*D
        T=rng.uniform(1,26)
        O=lambda t:exponential(t*A)@exponential(-t*H)
        U=lambda l,h:O(h)@adj(O(l))
        Y=lambda l,h:O(l)@integral(H,W,l,h)@adj(O(l))
        Z=lambda l,h:exponential(eps*integral(A,D,l,h))
        a,b,c=0.,T/2,T
        U1,U2=U(a,b),U(b,c)
        Z1,Z2=Z(a,b),Z(b,c)
        D1,D2=integral(A,D,a,b),integral(A,D,b,c)
        W1,W2=integral(A,W,a,b),integral(A,W,b,c)
        E=Y(a,c)
        equal('interaction product',U(a,c),U2@U1)
        equal('split conjugated integral',E,Y(a,b)+adj(U1)@Y(b,c)@U1)
        test('unitary splitting error',one(Z2@Z1-Z(a,c)),.5*eps**2*one(bracket(D2,D1)))
        test('two-level propagator error',one(U(a,c)-Z(a,c)),one(U2-Z2)+one(U1-Z1)+.5*eps**2*one(bracket(D2,D1)))
        test('unitary L1 to L2',la.norm(U1-Z1)**2,2*one(U1-Z1))
        test('commuting exponential',one(bracket(Z1,W2)),eps*one(bracket(D1,W2)))
        test('product trace inequality',one((U1-Z1)@W2),la.norm(U1-Z1)*la.norm(W2))
        test('mixed conjugation error',one(bracket(U1,W2)),eps*one(bracket(D1,W2))+2*la.norm(U1-Z1)*la.norm(W2))
        test('two-level integral error',one(E-W1-W2),one(Y(a,b)-W1)+one(Y(b,c)-W2)+one(bracket(U1,W2)))
        test('propagator direct short time',one(U1-Z1),n*eps**2*b**2)
        test('integral direct short time',one(Y(a,b)-W1),2*n*eps*b*b)
        test('trace pinching',one(B*mask),one(B))
def grid_checks():
    # finite sampled quasi-momenta in a reciprocal lattice
    a=1/96
    p=a*(np.arange(-70,71)+.271)
    u=p[:,None]-p[None,:]
    z=.047*np.sin(np.arange(len(p)))
    # matrix entries supported on several transfer scales
    seed=rng.normal(size=142)+1j*rng.normal(size=142)
    A=la.toeplitz(seed[:141],seed[:141].conjugate())
    A[np.diag_indices_from(A)]=.2
    A/=la.norm(A,2)
    V=g(p)[:,None]*A*g(p)[None,:]
    h=z-d(p)
    det=h[:,None]-h[None,:]
    for T in [1,9,69,118]:
        r=.08
        F1=V*phase(0,T/2,det)
        F2=V*phase(T/2,T,det)
        for Q,R in [(.02,.078),(.04,.04),(.011,.6),(.55,.16)]:
            X,Y=F1*(abs(u)<=Q),F2*(abs(u)<=R)
            P=abs(p)<=.31
            # random grid effectively integrated here by a deterministic fine mesh
            leak1=0.
            for shift in np.linspace(0,r,250,endpoint=False)+1e-5:
                i=np.floor((p-shift)/r)
                leak1+=a*la.norm(np.where(i[:,None]!=i[None,:],X,0))**2/250
            test('boundary frequency weight',leak1,min(1,1.01*Q/r)*a*la.norm(X)**2)
            if Q<=R:
                for shift in [.006,.017,.070]:
                    j=np.floor((p-shift)/r)
                    P=(j>=-4)&(j<4)
                    mask=P[:,None]&P[None,:]
                    same=(j[:,None]==j[None,:])&mask
                    near=abs((p-shift)/r-np.round((p-shift)/r))*r<=Q+1e-12
                    D=X*same
                    E=Y*same
                    C=Y*(mask&~same)
                    err=bracket(D-X,Y)*mask
                    test('edge support product bound',one(err),la.norm(((D-X)*P[:,None])[:,near])*la.norm(Y[near,:])+la.norm((D-X)[:,P][near,:])*la.norm(Y[:,near]))
                    equal('compressed commutator identity',bracket(D,E),bracket(D,Y)*same)
                    equal('crossing commutator identity',bracket(D,C),bracket(D,Y)*(mask&~same))
                    test('diagonal vs full',one(bracket(D,E)),one(bracket(X,Y)*mask)+one(err))
                    test('crossing vs full',one(bracket(D,C)),2*(one(bracket(X,Y)*mask)+one(err)))
            else:
                for shift in [.011,.065]:
                    j=np.floor((p-shift)/r)
                    P=(j>=-4)&(j<4)
                    mask=P[:,None]&P[None,:]
                    same=(j[:,None]==j[None,:])&mask
                    near=abs((p-shift)/r-np.round((p-shift)/r))*r<=R+1e-12
                    D=X*same
                    C=Y*(mask&~same)
                    test('narrower crossing product',one(bracket(D,C)),la.norm(D[:,near])*la.norm(C[near,:])+la.norm(C[:,near])*la.norm(D[near,:]))
if __name__=='__main__':
    derivative_checks()
    dynamic_checks()
    grid_checks()
    print('For equality tests max ratio is norm of error divided by tolerance.')
    for k,(n,r) in sorted(stats.items()):
        print(f'{k:45s} n={n:5d} max ratio {r:.8f}')
    print('PASS')
