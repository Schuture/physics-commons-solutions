"""Finite illustrations of the two direction/scale cautions in related.md."""
import numpy as np
from scipy.linalg import norm,eigh
from scipy.integrate import quad
def ballistic():
    rng=np.random.default_rng(33001)
    n=17
    a=np.arange(n)-n//2
    x,y=np.meshgrid(a,a)
    e=np.eye(n)
    K=np.diag(np.ones(n-1),1)
    K+=K.T.copy()
    H=np.kron(K,e)+np.kron(e,K)
    V=rng.normal(size=n**2)
    r2=(x*x+y*y).ravel()
    comm=x.ravel()[:,None]*H-H*x.ravel()
    assert norm(comm,2)<=2
    for g in [.2,.03,.001]:
        lam,U=eigh(H+np.diag(g*V))
        init=U[n*n//2]
        def m(t):
            u=U@(init*np.exp(-1j*t*lam))
            v=r2@abs(u)**2
            assert v<=8*t*t+1.e-12
            return v
        T=1.
        z=quad(m,0,T)[0]/T
        assert z<8*T*T/3
        print('disorder, time, normalized second moment / (g^-2 T), ballistic cap',g,T,
            g*g*z/T,8*g*g*T/3)
def harmonic():
    for R in [1,2,8,32]:
        # polynomial w=x_1^2-x_2^2 has squared gradient 4(x1^2+x2^2)
        avg=quad(lambda r: (8/3)*r**2*3*r**2/R**3,0,R)[0]
        print('radius, RMS derivative',R,avg**.5)
        assert abs(avg-8/5*R**2)<1e-10
ballistic()
harmonic()
