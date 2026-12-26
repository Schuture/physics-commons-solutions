"""Tests for the Cauchy pressure comparison and the near-balanced expansion, S4."""
from math import pi,log
import numpy as np
from numpy.linalg import det
from graph import close
from spins import alpha,f,lambdas,moment
import mpmath as mp
rng=np.random.default_rng(906591437)
def compare():
    worst=0.
    for rep in range(40):
        N=400
        n=rng.integers(1,7)
        P=[np.eye(4),np.eye(4)]
        for _ in range(n):
            Z=rng.normal(size=(N,4,4))*.11
            M=Z+Z.transpose(0,2,1)
            for j,a in enumerate([.9,1.2]):
                P[j]=(np.diag(a-.03*np.arange(4))+1j*M)@P[j]
        D,E=[det(np.eye(4)+p) for p in P]
        ratio=abs(np.vdot(D.conj(),E))/np.sqrt(np.vdot(D,D)*np.vdot(E,E)).real
        assert ratio<=1+1e-12
        worst=max(worst,ratio)
    print("40 finite auxiliary-field Cauchy comparisons, maximum ratio",worst)
def curvature():
    A=(1-log(2))/pi**2
    l0=sum(lambdas(1))
    for s in [.5,.1,.03,.01,.003,.001,.0003]:
        a,b=(1+s)**(1/3),(1-s)**(1/3)
        F=lambda u:(a*f(u/a)+b*f(u/b))/2
        As=3/pi**3*moment(lambda u:F(u)**2)
        diff=3/(4*pi**3)*moment(lambda u:(a*f(u/a)-b*f(u/b))**2)
        close(A-As,diff,1e-12)
        q=diff/s**2
        assert abs(q-1/(12*pi**2))<=.02*s*s+1e-9
        assert abs(sum(lambdas(b))-l0)<=.1*s*s
        assert 0<=sum(c**3*log(c) for c in (a,b))<=s*s
        print("polarization",s,"gap / zeta^2",q,"Lambda difference / zeta^2",(sum(lambdas(b))-l0)/s**2)
    print("predicted small-polarization limit",1/(12*pi**2))
def radial():
    mp.mp.dps=45
    def D(a,q,u):
        return a/(2*q)*mp.log(((a+q/2)**2+u**2)/((a-q/2)**2+u**2))
    def L(a,q,u):
        def integrand(t):
            a2=a*a
            return (max(0,a2-(t-q/2)**2)-max(0,a2-(t+q/2)**2))*t/(2*q*(t*t+u*u))
        return mp.quad(integrand,[0,abs(a-q/2),a+q/2])
    for a in map(mp.mpf,['.8','1','1.2']):
        for q in (mp.mpf('1e-4'),mp.mpf('.4'),2*a-mp.mpf('.001'),2*a+mp.mpf('.001'),mp.mpf('12')):
            for u in map(mp.mpf,['.0001','.23','2','60']):
                derivative=mp.diff(lambda x:L(x,q,u),a)
                assert abs(derivative-D(a,q,u))<1e-36
                if q<.5:
                    assert abs(derivative-a*a/(a*a+u*u))<=4*q*q/(1+u*u)
                elif q>=5:
                    assert abs(derivative)<=20/(q*q+u*u)
                else:
                    assert abs(derivative)<=20*(1+max(0,-mp.log(u)))/(1+u*u)
    print("response derivative and piecewise bounds passed")
    # Difference of squares for the finite part. Use the radial derivative
    # integrated over the interval between the two radii to avoid subtraction.
    t,w=np.polynomial.legendre.leggauss(140)
    u=(1+t)/(1-t)
    wu=2*w/(1-t)**2
    for s in [.5,.01,.0003]:
        a,b=(1+s)**(1/3),(1-s)**(1/3)
        x=((a+b)/2+(a-b)*t/2)[:,None]
        wx=(a-b)*w/2
        f0=wx@(x*x/(x*x+u*u))
        gap=0.
        for low,high in [(1e-6,.1),(.1,1.),(1,2.),(2,5.),(5.,1000.)]:
            for tv,wv in zip(t,w):
                q=np.exp(((1+tv)*log(high)+(1-tv)*log(low))/2)
                dq=(log(high)-log(low))/2
                der=x/(2*q)*np.log1p(2*x*q/((x-q/2)**2+u*u))
                delta=wx@der
                val=(wu@abs(delta**2-(q<1.)*f0**2))/s**2
                assert val<50*(q**2 if q<1. else 1. if q<5. else q**-3)
                gap+=val*dq*wv
        print("abs radial square-difference integral / zeta^2, zeta",s,":",gap)
if __name__=="__main__":
    compare();curvature();radial()
    print("PASS (numerical only)")

