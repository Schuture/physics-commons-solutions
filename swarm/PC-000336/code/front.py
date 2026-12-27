#!/usr/bin/env python3
"""Low-frequency angular intensity and time scale checks, in the homogeneous test."""
import numpy as np
from scipy.special import roots_legendre
from math import pi, log
def rule(a,b,n):
    x,w=roots_legendre(n)
    return (a+b)/2+(b-a)*x/2,w*((b-a)/2)
# A radial, smooth magnetic test cut plus curl source, integral one.
z,w=rule(0.,1.,120)
w*=z*z*np.exp(-1./(1.-z*z));w/=sum(w)
def F(k):
    return np.sinc(k[...,None]*(.5*z))@w
def tests():
    c,v=rule(-1.,1.,40)
    for n in [1.,1.6,2.5]:
        r,t=rule(.82,1.14,84)
        for q in (0,1):
            # sharp band; magnetic displacement literal value when q=0
            ang=2*pi*v@(1.-c*c)
            assert abs(ang-8*pi/3)<1.e-11
            h=.5*n**3*ang
            s=3+2*q
            C=4*pi/3*n**3*(1.14**s-.82**s)/s
            assert abs(C-h*sum(t*r**(2+2*q)))<1.e-10
            dev=[]
            for f in [1.,.5,.25,.1,.05,.01,.001]:
                val=h*sum(t*r**(2+2*q)*F(n*f*r)**2)
                assert val<C
                assert 0<=C-val<=pi*pi*(n*f*1.14)**2/4*C
                dev.append(val/C)
            assert min(np.diff(dev))>0
            print('n, q, leading constant, normalized weights at f=1, .1, .001',n,q,C,
                    dev[0],dev[3],dev[-1])
            # At constant weights, mollifying on the scale eps/f
            # changes a projected probe by the averaged optical character.
            for e in [.001,.01,.02,.1,.2,.3]:
                for f in [e/100,e/2,e*.8]:
                    cost=t@(r**(2*q+2)*abs(F(n*f*r)-F(n*e*r))**2)
                    assert np.sqrt(cost)<10*e
    # The two signs, transverse characteristic vs. direct average
    c,v=rule(-1.,1.,48)
    th=np.arange(72)*(2*pi/72)
    W=np.sqrt(1.-c[:,None]**2)
    K=np.stack([W*np.cos(th),W*np.sin(th),np.broadcast_to(c[:,None],(48,72))],axis=-1)
    u=np.array([1.,-.55,1.2])
    for sig in [-1,1]:
        s=-sig*K/1.32
        proj=u-(K@u)[...,None]*K
        p=np.sum(proj**2,axis=-1)
        val=(v@(p*s[:,:,1]**2).mean(axis=-1))*2*pi
        # <x_i^4>=1/5, <x_i²x_j²>=1/15
        ref=4*pi*((u@u)/3-(u@u+2*u[1]**2)/15)/1.32**2
        assert abs(val-ref)<1.e-12
    print('two-sign angular moment checked',val)
def scaling():
    for d in [.03,.31,1.,3.]:
        for b in (1.01,1.2,2.,3.):
            for j in (12,40,70,100,140,200):
                t=2.**j
                f=(2*t*d**2*j**b)**(-.25)
                assert abs(d*d*f**4*(2*t)-j**(-b))<1.e-13
                gamma=d*d*f*f*(1+abs(log(f)))**3
                assert gamma<100*(1+j)**3*2**(-.5*j)
                if j>40:
                    assert (t*f)**-4<f**2.5
                for s in (3,5):
                    assert abs((t*d**2*j**b)**(s/4)*f**s*2**(s/4)-1)<1.e-12
    print('dyadic sum, leakage and propagation powers checked')
def finite_range():
    # t=2^j and f=(1/(2t j^2))^(2/5)
    for j in (20,40,71,136,237):
        t=2.**j
        f=(2*t*j*j)**(-.4)
        cost=f+t*f**(2.5)
        assert cost<2./j**2
        assert (t*f)**(-4)<f**2.5
        assert abs(f**5*t*t*4*j**4-1.)<1.e-11
    print('general finite-range scaling checked')
if __name__=='__main__':
    finite_range()
    tests()
    scaling()
