"""Scalar arithmetic, cutoff, separation, spectral norm comparisons."""
import numpy as np
from scipy.linalg import eigvalsh
from scipy.integrate import trapezoid
from math import pi,log
rng=np.random.default_rng(160)
# Weighted norm comparison on finite matrices
worst=0.
for n in [2,4,12]:
    for run in range(100):
        q=rng.uniform(.01,.5)
        a=rng.normal(size=(n,n))
        k=a@a.T/n
        rho=np.diag(1+q*rng.uniform(-1.,1.,size=n))
        x=np.min(abs(eigvalsh(k-rho)))
        y=np.min(abs(eigvalsh(k,rho)-1.))
        worst=max(worst,y*(1-q)/x,x/((1+q)*y))
        assert worst<1.+1e-10
print("spectral comparison, worst of two ratios",worst)
# localization function cos^2(pi x/2) on [-1,1]
z=np.linspace(-1.,1.,1001)
C=np.cos(pi*z/2)**2
Cp=-pi*np.sin(pi*z)/2
Cpp=-.5*pi**2*np.cos(pi*z)
sq=lambda u: trapezoid(u**2,z)
c1=np.sqrt(sq(Cp)/sq(C))
c2=np.sqrt(sq(Cpp)/sq(C))
print("cutoff derivative norms / cutoff norm",c1,c2)
assert c1<=2 and c2<=6
assert abs(sq(C)-.75)<1e-10
# hand bounds on Abel coefficients, concentration, period and scale
assert np.exp(.45)<2 and np.exp(1.5)<5 and np.exp(.6)<2
assert np.sqrt(2)*10<16
assert 4*.36/(4*(1-.36))<=9/16+1e-14
assert 1.2/(1-9/16)<3
for m in [2,3,4,5,10,100,1000,100000,10**9]:
    h=1./(m-.5)
    a=.3*h
    P=10**10*m**8
    R=10**4*m
    dOmega=5*pi*m**2/P
    err=16*m**4*dOmega*R
    assert err<h/1000 and dOmega<1. and .6*m*h<=.8+1.e-12
    assert err+(4+4*c1+c2/R)/R<h/100
    assert log(6*m*10**12*m**13)-(1600./18)*log(m)<0
    assert .48/m<=np.sqrt(log(m)/m)
    print(f"m={m} trajectory error/h={err/h:.4g}, combined/h={(err+(4+4*c1+c2/R)/R)/h:.4g}, log union bound={log(6*m*10**12*m**13)-(1600./18)*log(m):.3f}")
    if m<100:
        # verify the grid argument for two almost-spectral points
        grid=np.linspace(-h/100,1+h*(1./16+1./100),20001)
        mask=(abs(grid[:,None]-np.arange(.5,m)*h)>=.29*h).all(1)
        d=abs(grid[mask]/h-np.rint(grid[mask]/h))
        assert d.max()<=.21+1e-12
        D=np.min(abs(np.add.outer(grid[mask][::10],grid[mask][::10])-1.))
        assert D>=.08*h-1e-12
        print(" grid test of width/h",D/h)
mx=np.zeros(3)
for delta in np.geomspace(1.e-45,.5,5000):
    L=log(2/delta)
    m=np.ceil(1.e5*L/delta**2)
    h=1/(m-.5)
    vals=[log(m)/(12*L),82*np.sqrt(log(m)/m)/delta,4.e-7*delta**2/L*12/h]
    mx=np.maximum(mx,vals)
assert mx.max()<1
print("m, amplitude, width maximum ratios to bounds",mx)
assert np.sqrt(2)/(2*pi)<.25 and 2*5600/(1-1./32)<12000
