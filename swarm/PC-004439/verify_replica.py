#!/usr/bin/env python3
"""Checks for a level-only form of interval nonresonance. No extrapolation."""
import os
for k in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[k] = "1"

import numpy as np
from math import pi
from scipy.linalg import schur
from verify_sensitivity import data,spectrum,minsep

seed=443921
rng=np.random.default_rng(seed)

def gap(z):
    phases=np.sort(np.angle(z))
    return 2*np.sin(min(np.diff(np.r_[phases,phases[0]+2*pi]))/2)

def shifts():
    worst=np.zeros(7)
    cases=0
    for n in (1,2,3,4):
        for _ in range(16):
            ops,_,U=data(n)
            h=rng.uniform(-2.,2.,n)
            z,q=spectrum(U(h))
            s=min(minsep(z),1.)
            grad=np.array([np.diag(q.conj().T@op@q).real for op in ops])
            v=rng.uniform(-1,1,n)
            p,r=np.triu_indices(len(z),1)
            dist=np.max(abs(grad[:,p]-grad[:,r]),axis=0)
            eta=min(s,min(dist),1.)
            # Test stationary event with u an upper bound on one pair slope
            i=np.argmin(dist)
            u=dist[i]+.0001
            if u<=1:
                t=u*s/(32*n)
                w,Q=spectrum(U(h+t*v),z)
                tensor=(w[:,None]*z.conj()).ravel()
                drift=w*z.conj()
                pair=abs(drift[p[i]]-drift[r[i]])
                worst[0]=max(worst[0],gap(tensor)/(pair+1e-13))
                worst[1]=max(worst[1],pair/(u*u*s+1.e-13))
                worst[2]=max(worst[2],np.max(abs(w-z))/(n*t))
                change=max(np.max(abs(np.diag(Q.conj().T@op@Q).real-a))
                           for op,a in zip(ops,grad))
                worst[3]=max(worst[3],change*s/(4*n*t))
                cases+=1
            # Shifted gap at a fixed non-infinitesimal scale
            hh=h+.72*v
            w,Q=spectrum(U(hh))
            tensor=(w[:,None]*z.conj()).ravel()
            worst[4]=max(worst[4],gap(tensor)/minsep(z))
            # The full tensor spectrum agrees with the product list
            if n<=3:
                P=np.kron(U(hh),U(h).conj().T)
                worst[5]=max(worst[5],abs(minsep(np.diag(schur(P,output="complex")[0]))
                                              -gap(tensor)))
            # A slab in one shifted component
            d=eta**2/32
            x=np.argmax(abs(grad[:,p[i]]-grad[:,r[i]]))
            l=[]
            for t in np.linspace(-d,d,15):
                a=h.copy()
                a[x]+=t
                w,Q=spectrum(U(a),z)
                ph=-np.angle(w/z)
                l.append(ph[p[i]]-ph[r[i]])
            slopes=np.abs(np.diff(l)/(d/7.))
            assert min(slopes)>=.5*eta-2e-7
            worst[6]=max(worst[6],.5*eta/(min(slopes)+1.e-12))
    print("stationary-pair test count",cases)
    print("max ratios tensor/pair, pair/threshold, level speed, HF variation,"
          " tensor/base, tensor gap error, projected slope",worst)
    assert cases>5 and max(worst)<1.0001 and worst[5]<1.e-12

def macro():
    # Integrated kernel, equivalent power inequalities, Young and small balls
    worst=np.zeros(6)
    for delta in (.08,.3,1.):
        for nu in (.52*delta,.7*delta,delta):
            for u in (.05,.001,1.e-10):
                s=u**((2*nu-delta)/delta)
                q=nu*(2*nu-delta)/delta
                worst[0]=max(worst[0],abs(s**nu/u**q-1.))
                worst[1]=max(worst[1],abs((u*u*s)**nu/(u*s)**delta/u**q-1.))
            mu=1.2*delta
            for u in (.5,.02,.0001):
                r=(np.arange(1,100001)/100000.)**(1./delta)
                x=np.mean(np.minimum(1.,(u/r)**mu))
                worst[2]=max(worst[2],x/((1.+delta/(mu-delta))*u**delta))
    size=2**16
    h=2*pi*(np.arange(size)+.5)/size
    edges=np.linspace(0,2*pi,513)
    p=8./5.
    q=p/(2-p)
    for g in (0.,.007,.37,1.):
        omega=np.arccos(np.cos(g)*np.cos(h))
        speed=2*np.cos(g)*np.abs(np.sin(h))/np.sin(omega)
        worst[3]=max(worst[3],np.max(2*np.cos(g)*np.abs(np.sin(h))/speed))
        for t in (0.,.08,.7):
            beta=np.arccos(np.cos(t)*np.cos(h))
            def rho(a):
                c=np.histogram(a%(2*pi),bins=edges)[0].astype(float)
                return c/c.mean()
            f,d=rho(2*omega),rho(-2*beta)
            conv=np.fft.ifft(np.fft.fft(f)*np.fft.fft(d)).real/len(f)
            a=np.mean(abs(conv)**q)**(1./q)
            b=(np.mean(f**p)*np.mean(d**p))**(1./p)
            worst[4]=max(worst[4],a/b)
            for r in (1,5,37):
                mass=max(np.sum(np.roll(conv,k)[:r]) for k in range(len(f)))/len(f)
                worst[5]=max(worst[5],mass/(b*(r/len(f))**.75))
    print("macro balance errors, integral ratio, speed, Young, arc mass",worst)
    assert max(worst[:2])<1.e-12 and max(worst)<1.0000001
if __name__=='__main__':
    print('seed',seed)
    shifts()
    macro()
