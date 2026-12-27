"""Test the stationary/physical identity and filtered time bounds in small models."""
import numpy as np
from scipy.linalg import solve, norm
from scipy.integrate import quad_vec
from numpy.polynomial.legendre import leggauss
def representation(n=7):
    # Periodic spatial chain with iid bits on a discrete n-cycle, general weighted
    # source. On the stationary side a shift of the configuration is one lattice step.
    count=1<<n
    i=np.arange(count)
    step=(i//2)+(i%2)*(count//2)
    bits=((i[:,None]>>np.arange(n))&1)*2.-1.
    w=1+.4*bits
    u=bits+.3*np.roll(bits,-1,axis=-1)+.22j*np.roll(bits,2,axis=-1)
    z=.8+.09j
    shift=np.eye(count)[step]
    a=np.eye(n)
    J=np.roll(a,-1,axis=0)
    H=2*a-J-J.T
    for l in range(n):
        p=2*np.pi*l/n
        D=2*np.eye(count)-np.exp(1j*p)*shift-np.exp(-1j*p)*shift.T
        rs=solve(D-z*np.diag(w[:,0]),u[:,0])
        g=np.mean(rs*u[:,0].conj())
        f=u*np.exp(1j*p*np.arange(n))
        y=np.linalg.solve(H-z*w[:,:,None]*a,f[...,None])[...,0]
        v=np.mean(y[:,0]*f[:,0].conj())
        print('mode, weighted field response, representation error',l,g,abs(g-v))
        assert abs(g-v)<2.e-12 and v.imag>0
def analyticity():
    # Uniform top resolvent on a disk of energy, inverse identity
    rng=np.random.default_rng(4194)
    n=10
    A=rng.normal(size=(n,n))
    A=A+A.T
    B=rng.normal(size=(n,n))
    B=B.T@B/n+np.eye(n)
    U=np.eye(n)
    for h in (1.,.1,.01):
        E=np.linalg.eigvalsh(A)[3]
        H=A-(E+1.e-8j)*U-1j*h*B
        R=np.linalg.inv(H)
        worst=0.
        for t in np.arange(120)*np.pi/60:
            z=.45*h*np.exp(1j*t)
            F=np.linalg.inv(H-z*U)
            ratio=norm(F,2)*h
            worst=max(ratio,worst)
            assert ratio<1/.55+1.e-7
            assert norm(F-R-z*R@F,2)<1.e-8
        print('height, largest relative norm on energy circle',h,worst)
    # Compact filter, compare high-order integration by parts for an upper
    # response and its lower conjugate with polynomial source factor.
    x,w=leggauss(384)
    F=np.polynomial.Polynomial([1,0,-1])**14
    a=.3; b=.23
    for T in (5.,20.,50.,90.):
        for s in (1,-1):
            t=x-a-1j*s*b
            Z=w*np.exp(-1j*T*x)
            v=np.sum(Z*F(x)/t)
            for m in (1,3,7):
                d=np.zeros_like(t)
                fact=1
                for k in range(0,m+1):
                    if k>0:fact*=-(m-k+1)
                    d+=fact*F.deriv(m-k)(x)/t**(k+1)
                out=np.sum(Z*d)/(1j*T)**m
                bound=w@abs(d)/T**m
                assert abs(v-out)<3.e-9 and abs(v)<bound+1.e-10
            print('T, sign, modulus, bound at order 7',T,s,abs(v),bound)
if __name__=='__main__':
    representation()
    analyticity()
    print('all stationary tests passed')
