"""Floating point checks of the inequalities for the phase-rounding proof.
Run with python3 scripts/elementary_checks.py from submission/.
"""
from math import pi, sqrt, log, exp, ceil
import numpy as np
from scipy.special import logsumexp
from torus_checks import Grid


def prob_check():
    # All configurations on a small angular mesh. Integrate over suffixes.
    n=5
    m=10
    g=Grid(n)
    p=(np.indices([m]*n)+0.5)*2*pi/m
    x=g.mu(p.reshape(n,-1).T)
    f=g.W(p.reshape(n,-1).T).reshape([m]*n)
    w=x.prod(axis=-1)**(-0.5)
    for i in range(n):
        for j in range(i):
            w*=(x[:,i]-x[:,j])/np.sqrt(
                (x[:,i]-g.a[j])*(x[:,i]-g.b[j])*
                (x[:,j]-g.a[i])*(x[:,j]-g.b[i]))
    w=(w/w.sum()).reshape([m]*n)
    fw=f*w
    mean=fw.sum()
    t=np.linspace(0,1,121)
    tail=np.array([(w*(np.abs(f-mean)>s)).sum() for s in t])
    bound=2*np.exp(-8*n*t*t/81)
    print('n=5 discrete angular quadrature, mean, variance, max ratio tail/bound',
          *(f'{y:.6g}' for y in [mean, ((f-mean)**2*w).sum(), max(tail/bound)]))
    assert max(tail/bound)<=1.
    mgf=0.
    for k in range(n,0,-1):
        ww=w.sum(axis=-1)
        nextfw=fw.sum(axis=-1)
        d=fw/w-(nextfw/ww)[...,None]
        ran=np.ptp(d,axis=-1)
        print('  k=',k,'conditional expectation range',ran.max(),'bound',4.5/n)
        assert ran.max()<=4.5/n
        for a in [0.01,-0.1,0.1,-1,1,-8,8,40]:
            m=logsumexp(np.log(w/ww[...,None])+a*d,axis=-1)
            mgf=max(mgf,max((m/(a*a*ran**2/8)).flat))
        w,fw=ww,nextfw
    print('max log mgf / quadratic upper bound',mgf)
    assert mgf<=1.000001


def sumset_check():
    for n in [1,2,5,10,24]:
        h=1/n
        lam=1-h/8
        eps=h/200
        j=np.indices((n,)*3).sum(axis=0)
        lo=j*h-3*eps
        hi=(j+0.75)*h+3*eps
        d=min(np.maximum(lam-hi,lo-lam).min(), 1-3*eps-lam)
        assert d>=0.11*h-1.e-14
        assert 2*d/(4/3)/lam>=0.16/n-1.e-14
        prod=np.prod(np.arange(1,n+1)/(np.arange(1,n+1)-0.75))
        assert prod<=4*n
        print(f'n={n} distance/h={d/h:.12g}, ground squared ratio bound={prod:.6g} <= {4*n}')


def localization_check():
    s=np.linspace(-1,1,10001)
    chi=[np.cos(pi*s/2)**2, -0.5*pi*np.sin(pi*s), -0.5*pi**2*np.cos(pi*s)]
    norms=[sqrt(np.trapezoid(x*x,s)) for x in chi]
    assert np.allclose(norms,[sqrt(3)/2,pi/2,pi*pi/2])
    print('cutoff L2 norms', norms)
    # Direct finite-dimensional check of the averaged commutator estimate
    # using a wave on a circle, localizing at centers on the same circle.
    L,R=60,8
    x=np.arange(1024)*L/1024
    k=2*pi/L*12
    u=np.exp(1j*k*x)
    V=0.02*np.cos(2*pi*x/L)
    err=np.linalg.norm(V*u)/np.linalg.norm(u)
    ratios=[]
    for center in x[::8]:
        t=((x-center+L/2)%L-L/2)/R
        mask=np.abs(t)<1
        c=np.cos(pi*t/2)**2*mask
        cp=-pi/(2*R)*np.sin(pi*t)*mask
        cpp=-pi*pi/(2*R*R)*np.cos(pi*t)*mask
        ratios.append(np.linalg.norm((V*c-2j*k*cp-cpp)*u)/np.linalg.norm(c*u))
    lhs=np.linalg.norm(ratios)/sqrt(len(ratios))
    rhs=err+(2*k*norms[1]/R+norms[2]/R**2)/norms[0]
    assert min(ratios)<=lhs<=rhs<9/R
    print(f'localized residuals min={min(ratios):.6g} rms={lhs:.6g} Minkowski={rhs:.6g} coarse={9/R:.6g}')


def constants():
    # Use log values to reach very small delta, with a smooth majorant for ceiling.
    print('n=1e5*delta^-2*log(2/delta) rounded up. Sampled endpoints.')
    maxratios=np.zeros(11)
    for x in np.r_[np.linspace(log(2),30,4096), np.linspace(30,4000,4096)]:
        L=log(2)+x
        # log n of the unrounded n. Plus 1 in upper bound and minus nothing in lower.
        a=log(1.e5)+2*x+log(L)
        b=a+exp(-a)
        h=exp(-a)
        lam=1-h/8
        sqrt_n_inv=exp(-a/2)
        over_delta=exp(x-a)
        prob=2.e8*exp((8-8*121/81)*a)
        grid_slope=6+72*pi*exp(-3.5*a)/1.e8
        local=72*pi*4096/1.e8*sqrt_n_inv
        residual=1+4*pi/sqrt(3)+pi*pi/sqrt(3)*h/4096
        inclusion=local+9/4096
        bottom=local+4*pi*pi/3/4096**2
        amp=3*(22*sqrt(b/(1.e5*L))+(14+0.005)*over_delta)/lam
        width=2*0.11/(4/3)/lam/(1.e5+L**(-1)*exp(-2*x))
        pl=sqrt(0.625*lam)/(2*pi)
        ph=sqrt(2.375*lam)/(2*pi)
        ratios=[b/(10*L),prob, grid_slope/7, local/0.001,residual/9,
                inclusion/0.005,bottom/0.005,amp/(2/3),1.5e-6/width,0.125/pl,ph/0.25]
        maxratios=np.maximum(ratios,maxratios)
    print('worst LHS/RHS for log n, failure, slope, local, residual, inclusion, bottom, contrast, width, cell lower, cell upper')
    print(maxratios)
    assert max(maxratios)<=1
    for d in [0.5,0.1,0.01,1.e-5]:
        L=log(2/d)
        n=ceil(1.e5*L/d**2)
        print(f'delta={d:.5g} n={n} P={1.e8*n**6:.6g} lower={1.5e-6*d*d/L:.6g}')


if __name__=='__main__':
    prob_check()
    sumset_check()
    localization_check()
    constants()
