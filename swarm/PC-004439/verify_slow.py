#!/usr/bin/env python3
"""Logarithmic-coordinate tests of the varying exponents in MASS, including the resolution hierarchy."""
from math import exp,log,sqrt,log1p
from random import Random
seed=443955
rng=Random(seed)
print("seed",seed)

# u=log(h_n), h_n=log(n+2). Some of the n used for testing are beyond any physical volume.
def L(x):
    if x<=4: return 0.
    return x*exp(-sqrt(log(x)))-4*exp(-sqrt(log(4)))
def theta(t):
    return t*exp(-.25*L(log(t) if t>0 else -1.))
err=0
for i in range(12000):
    a,b=exp(rng.uniform(-12,600)),exp(rng.uniform(-12,600))
    ratio=theta(a+b)/(theta(a)+theta(b))
    assert theta(a+b)>=(1-2.e-13)*max(theta(a),theta(b))
    assert ratio<1+2.e-13
    err=max(err,ratio)
print("subadditivity ratio %.12f"%err)
# Rescale small differences by z=alpha/sqrt(u) and rationalize the square root.
for u in [121,225,400,900,1600,2500,10000]:
    a=exp(-2*sqrt(u))
    z=a/sqrt(u)
    bounds=[]
    for rho in (.9,1.,1.1):
        dv=log1p(-rho*a)
        gain=(-dv)/(sqrt(u)+sqrt(u+dv))
        logc=4*gain
        logd=10*gain
        roundloss=-log1p(-exp(-4*sqrt(u+dv))/log(2.))
        kloss=log1p(6*exp(-4*sqrt(u)))
        assert logd/z>4 and (logc+roundloss+kloss)/z<3
        bounds.append([(logc+roundloss+kloss)/z,logd/z])
    print("u %d rounded loss/z %.8f gain/z %.8f"%(u,max(b[0] for b in bounds),min(b[1] for b in bounds)))
for u in (1.e7,1.e8,1.e9,1.e10,1.e12):
    # Uses only logs of positive factors, without computing exp(u).
    root=sqrt(u)
    logF=log(10)+u+.5*L(u)
    logalpha=-2*root
    logz=logalpha-log(root)
    logr=logF+logalpha-log(8)
    logB=u+.125*L(u)
    logM=u+.0625*L(u)
    logy=u+.75*L(u)
    logbase=u-.0625*L(u)
    cut_cost=logF-L(logF)-(u+logalpha)
    summation_margin=logz+logr-.25*L(logr)-10*root-logB
    parent_margin=logF+logalpha-u
    large_charge=log(12)-root  # ratio of 3h alpha to h exp(-sqrt u)/4
    bottom_cap=logM+4*sqrt(log(logM))+log(500.)-logF
    bottom_geometry=(logM-u)-3*logM*exp(-2*sqrt(log(logM)))
    final_marks=logy-L(logy)-u
    first_scale=logbase+.125*L(logbase)-u
    print("u %.0e log margins for cuts, summation, restoration, cap probability, bottom cap, geometry, final marks, first scale"%u)
    positive=(-cut_cost,summation_margin,parent_margin,-large_charge,-bottom_cap,bottom_geometry,-final_marks,first_scale)
    print(" ".join("%.6g"%v for v in positive))
    assert min(positive)>1 if u>=1.e8 else min(positive)<0
