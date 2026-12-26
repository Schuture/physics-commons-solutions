"""Finite examples checking the thermal reduction. No bounds are certified."""
import numpy as np
from math import factorial,sqrt,pi,log
from itertools import combinations,product
from scipy.linalg import expm,block_diag
from numpy.polynomial.hermite_e import hermegauss
from graph import close
rng=np.random.default_rng(120809)
def ext(M):
    n=len(M); blocks=[]
    for k in range(n+1):
        tmp=np.array(list(combinations(range(n),k)),dtype=int)
        blocks.append(np.linalg.det(M[tmp[:,None,:,None],tmp[None,:,None,:]]))
    return block_diag(*blocks)
def lift(M):
    n=len(M)
    return sum((1j)**(-j)*ext(np.eye(n)+(1j)**j*M) for j in range(4))/4
def check():
    h=np.diag([-.3,.4])
    u=np.array([[1.,.2],[.2,-.7]])
    v=np.array([[-.5,.4],[.4,.2]])
    vs=[u,v]
    def step(a,b,dt):
        return ext(np.eye(2)-dt*h+1j*dt*(a*u+b*v))
    I=np.eye(4)
    S=lambda x:np.kron(I,x)+np.kron(x,I)
    H=S(lift(h))
    for x in vs:
        ux=S(lift(x))
        H+=.5*(ux@ux-S(lift(x@x)))
    t,w=hermegauss(6)
    err=[]
    for dt in [.02,.01,.005,.0025]:
        def expect(sign,shift=np.zeros(2)):
            ans=np.zeros((16,16),dtype=complex)
            for i,j in product(range(len(t)),repeat=2):
                a,b=np.array([t[i],t[j]])/sqrt(dt)+shift
                ans+=w[i]*w[j]/(2*pi)*np.kron(step(a,b,dt),step(sign*a,sign*b,dt))
            return ans
        A=expect(1)
        close(A,A.conj().T)
        err.append(np.linalg.norm(A-expm(-dt*H))/dt**2)
        assert max(err)<30
        B=expect(-1)
        b,O=np.linalg.eigh(B)
        assert min(b)>.7
        inv=(O*b**(-.5))@O.conj().T
        for j in range(50):
            shift=rng.normal(size=2)*10**rng.uniform(-1,2)
            shifted=expect(-1,shift)
            close(shifted.conj().T,expect(-1,-shift))
            assert log(np.linalg.norm(inv@shifted@inv,2))<40*dt**2*(shift@shift)
        for n in (2,4,7):
            assert np.trace(np.linalg.matrix_power(B,n)).real>=np.trace(np.linalg.matrix_power(A,n)).real-1e-10
            U=np.eye(2)
            D=np.zeros((2*n,2*n),complex)
            for j in range(n):
                a,b=rng.normal(size=2)/sqrt(dt)
                m=np.eye(2)-dt*h+1j*dt*(a*u+b*v)
                U=m@U
                D[2*j:2*j+2,2*j:2*j+2]=-m
                k=(j+1)%n
                D[2*j:2*j+2,2*k:2*k+2]=(1 if k else -1)*np.eye(2)
            close(np.linalg.det(D),np.linalg.det(np.eye(2)+U))
    print("transfer identity, shift, determinant, Trotter error / step^2",err)
def fields():
    for g in [.1,.01,.001,1e-5]:
        B=g**(-.68)
        def w(q):
            return 4*pi*g*(-np.expm1(-q*q/(4*B*B)))/(q*q)
        for r in np.geomspace(1,10*B,24):
            a=max(r,B)
            for q in np.geomspace(.1,10*a,60):
                assert np.exp(-q**2/a**2)<=4*a**2*w(q)/g
        n0=20
        # One-dimensional free-sphere discretization in radial energy only
        d=2.**(-np.arange(n0))
        A=(np.minimum.outer(d,d)/np.maximum.outer(d,d))**.5
        assert np.linalg.norm(A,2)<7
        for e in np.geomspace(.001,2,100):
            r=g/B**1.5*sqrt(e)
            assert r<=g**1.01*e+g**3
    print("kinetic shells, tail majorants and kinetic subtraction passed")
def time():
    for dt,n in [(.02,128),(.002,256)]:
        beta=n*dt
        omega=(2*np.arange(n)+1)*pi/beta
        for x in (-.2,.8,1.2):
            D=(np.exp(1j*dt*omega)-1)/dt+x
            G=1/D
            u=1-dt*x
            close(G.sum()/beta,-u**(n-1)/(1+u**n))
            for y in (-.2,.8,1.2):
                J=1/(D+y-x)
                b=np.array([(G*np.roll(J,i)).sum()/beta for i in range(n)])
                close(b.sum()/beta,G.sum()*J.sum()/beta**2)
                close(b[0],(G.sum()-J.sum())/(beta*(y-x)) if x!=y else np.sum(G*G)/beta)
    print("thermal equal-time contraction and contact passed")
if __name__=='__main__':
    fields();time();check()

